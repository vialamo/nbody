#include "density.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "config.h"
#include "debug_utils.h"
#include "gas.h"
#include "kernels.h"
#include "math_utils.h"

namespace DensitySolver {

namespace {

// Slight gather slack avoids re-walking the LBVH when h grows by a few percent
// across Newton-Raphson iterations in expanding flows
constexpr double CACHE_PAD_FACTOR = 1.08;

void gather_neighbor_distances(const GasParticleSystem& gas,
                               size_t particle_idx, double h_gather,
                               const Vec3& domain_size,
                               std::vector<double>& out_r) {
    out_r.clear();
    const double search_sq = h_gather * h_gather;
    const double p1_x = gas.pos_x[particle_idx];
    const double p1_y = gas.pos_y[particle_idx];
    const double p1_z = gas.pos_z[particle_idx];

    LBVH::traverse(
        gas.bvh_nodes.data(), gas.pos_x.data(), gas.pos_y.data(),
        gas.pos_z.data(), p1_x, p1_y, p1_z, search_sq, domain_size,
        [&](int /*j*/, double /*dx*/, double /*dy*/, double /*dz*/, double r2) {
            if (r2 < search_sq) {
                out_r.push_back(std::sqrt(r2));
            }
        });
}

inline void evaluate_density_sum_from_cache(double h,
                                            const std::vector<double>& cached_r,
                                            double& out_n, double& out_dn_dh,
                                            int& out_num_neighb) {
    double sum_n = 0.0;
    double sum_dn_dh = 0.0;
    int count = 0;

    const size_t n_cached = cached_r.size();
    for (size_t k = 0; k < n_cached; ++k) {
        const double r = cached_r[k];
        if (r < h) {
            double W = 0.0;
            double dWdh = 0.0;
            Kernels::cubic_spline(r, h, W, dWdh);
            sum_n += W;
            sum_dn_dh += dWdh;
            count++;
        }
    }

    out_n = sum_n;
    out_dn_dh = sum_dn_dh;
    out_num_neighb = count;
}

void accumulate_moment_tensor(const GasParticleSystem& gas, size_t particle_idx,
                              double h, const Vec3& domain_size, double& e00,
                              double& e01, double& e02, double& e11,
                              double& e12, double& e22, double& weight_sum) {
    e00 = 0.0;
    e01 = 0.0;
    e02 = 0.0;
    e11 = 0.0;
    e12 = 0.0;
    e22 = 0.0;
    weight_sum = 0.0;

    const double* pos_x = gas.pos_x.data();
    const double* pos_y = gas.pos_y.data();
    const double* pos_z = gas.pos_z.data();
#ifndef USE_GEOMETRIC_MATRIX
    const double* mass = gas.mass.data();
    const double* rho = gas.rho.data();
#endif

    const double p1_x = pos_x[particle_idx];
    const double p1_y = pos_y[particle_idx];
    const double p1_z = pos_z[particle_idx];
    const double search_sq = h * h;

    LBVH::traverse(gas.bvh_nodes.data(), pos_x, pos_y, pos_z, p1_x, p1_y, p1_z,
                   search_sq, domain_size,
                   [&](int j, double dx, double dy, double dz, double r2) {
                       if (static_cast<size_t>(j) == particle_idx) return;

                       if (r2 < search_sq) {
                           const double r = std::sqrt(r2);
                           double W = 0.0;
                           Kernels::cubic_spline_value(r, h, W);

#ifdef USE_GEOMETRIC_MATRIX
                           const double weight = W;
#else
                           const double weight = W * (mass[j] / rho[j]);
#endif

                           e00 += dx * dx * weight;
                           e01 += dx * dy * weight;
                           e02 += dx * dz * weight;
                           e11 += dy * dy * weight;
                           e12 += dy * dz * weight;
                           e22 += dz * dz * weight;
                           weight_sum += weight;
                       }
                   });
}

#ifdef USE_DUAL_METRIC_MFM

// Continuum 1D second moment of the 3D cubic spline kernel on [0, h]:
// (1/3) * \int_0^h r^2 W(r, h) 4 pi r^2 dr = (3 / 40) h^2 = 0.075 h^2
constexpr double CUBIC_SPLINE_SECOND_MOMENT = 0.075;
constexpr double DEFAULT_DUAL_METRIC_EPSILON = 0.08;

// Minimum neighbor kernel-volume fraction before an almost-empty void stencil
// smoothly anchors its gradient scale back to E_ref (prevents single-neighbor
// grazing pops at r -> h while staying 1.0 in all populated stencils/clumps).
constexpr double MIN_NEIGHBOR_WEIGHT_FRAC = 0.10;

// Compactly-transitioned C^2 quintic window on s >= 0:
// - s >= eps: w = 1, b_inv = 1 / s (exact inverse, zero asymptotic floor)
// - 0 < s < eps: t = s / eps, w = t^3 (10 - 15t + 6t^2), b_inv = w / s
//   evaluated without dividing by s, matching 1/s in value, 1st, and 2nd
//   derivatives at s = eps.
inline void evaluate_flat_top_c2_filter(double s, double eps, double& out_w,
                                        double& out_b_inv) {
    if (s >= eps) {
        out_w = 1.0;
        out_b_inv = 1.0 / s;
    } else if (s > 0.0) {
        const double t = s / eps;
        const double t2 = t * t;
        const double poly = 10.0 - 15.0 * t + 6.0 * t2;
        out_w = (t2 * t) * poly;
        out_b_inv = (t2 * poly) / eps;
    } else {
        out_w = 0.0;
        out_b_inv = 0.0;
    }
}

double build_dual_metric_matrices(const GasParticleSystem& gas,
                                  size_t particle_idx, double h,
                                  const Vec3& domain_size, double eps_reg,
                                  Eigen::Matrix3d& B_grad,
                                  Eigen::Matrix3d& B_face,
                                  double& out_stencil_quality) {
    double e00, e01, e02, e11, e12, e22, weight_sum;
    accumulate_moment_tensor(gas, particle_idx, h, domain_size, e00, e01, e02,
                             e11, e12, e22, weight_sum);

    const double h_sq = h * h;
#ifdef USE_GEOMETRIC_MATRIX
    const double n_i = gas.rho[particle_idx] / gas.mass[particle_idx];
    const double E_ref = CUBIC_SPLINE_SECOND_MOMENT * n_i * h_sq;
    const double weight_sum_norm = (n_i > 0.0) ? (weight_sum / n_i) : 0.0;
#else
    const double E_ref = CUBIC_SPLINE_SECOND_MOMENT * h_sq;
    const double weight_sum_norm = weight_sum;
#endif

    if (!(E_ref > 0.0)) {
        B_grad.setZero();
        B_face.setZero();
        out_stencil_quality = 0.0;
        return -1.0;
    }

    const double inv_E_ref = 1.0 / E_ref;
    const double trace_E = e00 + e11 + e22;

    // Isolated or subnormal-trace particle: zero gradient, isotropic face
    if (!(trace_E > 1e-30 * E_ref)) {
        B_grad.setZero();
        B_face = inv_E_ref * Eigen::Matrix3d::Identity();
        out_stencil_quality = 0.0;
        return -1.0;
    }

    // Trace-normalize S_tilde so tr(S_tilde) == 3 and eigenvalues lie in [0, 3]
    // regardless of box units, h, or sub-h_min clump compactness
    const double mean_eig_E = trace_E / 3.0;
    const double inv_mean_eig_E = 1.0 / mean_eig_E;

    Eigen::Matrix3d S_tilde;
    S_tilde << e00 * inv_mean_eig_E, e01 * inv_mean_eig_E, e02 * inv_mean_eig_E,
        e01 * inv_mean_eig_E, e11 * inv_mean_eig_E, e12 * inv_mean_eig_E,
        e02 * inv_mean_eig_E, e12 * inv_mean_eig_E, e22 * inv_mean_eig_E;

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(S_tilde);
    if (solver.info() != Eigen::Success) {
        B_grad.setZero();
        B_face = inv_E_ref * Eigen::Matrix3d::Identity();
        out_stencil_quality = 0.0;
        return -1.0;
    }

    const Eigen::Vector3d tilde_evals = solver.eigenvalues();
    const double max_tilde = tilde_evals(2);  // Sorted ascending
    if (!(max_tilde > 0.0)) {
        B_grad.setZero();
        B_face = inv_E_ref * Eigen::Matrix3d::Identity();
        out_stencil_quality = 0.0;
        return -1.0;
    }

    // Diagnostic unregularized Frobenius condition number for HDF5 snapshots
    double cond_num = -1.0;
    if (tilde_evals(0) > 1e-18 * max_tilde) {
        const double norm_s_sq = tilde_evals(0) * tilde_evals(0) +
                                 tilde_evals(1) * tilde_evals(1) +
                                 tilde_evals(2) * tilde_evals(2);
        const double norm_inv_sq = 1.0 / (tilde_evals(0) * tilde_evals(0)) +
                                   1.0 / (tilde_evals(1) * tilde_evals(1)) +
                                   1.0 / (tilde_evals(2) * tilde_evals(2));
        cond_num = (1.0 / 3.0) * std::sqrt(norm_s_sq * norm_inv_sq);
    }

    // Decoupled reference scales:
    // - B_grad anchors to tr(E)/3 in all populated stencils (shell_trust == 1),
    //   preserving exact 2nd-order gradients even in sub-h_min 3D clumps, while
    //   blending smoothly to E_ref if a void stencil is nearly empty.
    // - B_face anchors to E_ref = 0.075 h^2 so pressure forces remain CFL-safe.
    double shell_trust = 0.0;
    double unused_shell_inv = 0.0;
    evaluate_flat_top_c2_filter(weight_sum_norm, MIN_NEIGHBOR_WEIGHT_FRAC,
                                shell_trust, unused_shell_inv);

    const double E_grad_ref = mean_eig_E + (1.0 - shell_trust) * E_ref;
    const double inv_E_grad_ref = 1.0 / E_grad_ref;

    const double grad_scale = mean_eig_E * inv_E_grad_ref;
    const double face_scale = mean_eig_E * inv_E_ref;
    const double eps = (eps_reg > 0.0) ? eps_reg : DEFAULT_DUAL_METRIC_EPSILON;

    Eigen::Vector3d bg_evals;
    Eigen::Vector3d bf_evals;
    double quality = shell_trust;

    for (int d = 0; d < 3; ++d) {
        const double lam_tilde = std::max(0.0, tilde_evals(d));

        double w_grad = 0.0;
        double bg_norm = 0.0;
        evaluate_flat_top_c2_filter(lam_tilde * grad_scale, eps, w_grad,
                                    bg_norm);
        bg_evals(d) = bg_norm * inv_E_grad_ref;

        double w_face = 0.0;
        double bf_inv_norm = 0.0;
        evaluate_flat_top_c2_filter(lam_tilde * face_scale, eps, w_face,
                                    bf_inv_norm);
        bf_evals(d) = (bf_inv_norm + (1.0 - w_face)) * inv_E_ref;

        quality *= std::min(w_grad, w_face);
    }

    const Eigen::Matrix3d& Q = solver.eigenvectors();
    B_grad = Q * bg_evals.asDiagonal() * Q.transpose();
    B_face = Q * bf_evals.asDiagonal() * Q.transpose();

    // Enforce exact bit-symmetry so pairwise face areas satisfy A_ji = -A_ij
    B_grad = 0.5 * (B_grad + B_grad.transpose());
    B_face = 0.5 * (B_face + B_face.transpose());
    out_stencil_quality = std::clamp(quality, 0.0, 1.0);

    return cond_num;
}

#else  // !USE_DUAL_METRIC_MFM

// Trace-normalized symmetric 3x3 inverse + Frobenius condition number.
// Completely invariant to h/box scale; sets B = 0 and returns -1.0 if singular
inline double invert_symmetric_and_compute_condition(double e00, double e01,
                                                     double e02, double e11,
                                                     double e12, double e22,
                                                     Eigen::Matrix3d& B) {
    const double trace = e00 + e11 + e22;
    if (!(trace > 0.0)) {
        B.setZero();
        return -1.0;
    }

    const double inv_scale = 3.0 / trace;
    const double s00 = e00 * inv_scale;
    const double s01 = e01 * inv_scale;
    const double s02 = e02 * inv_scale;
    const double s11 = e11 * inv_scale;
    const double s12 = e12 * inv_scale;
    const double s22 = e22 * inv_scale;

    // 6 unique cofactors of the normalized symmetric matrix
    const double c00 = s11 * s22 - s12 * s12;
    const double c01 = s02 * s12 - s01 * s22;
    const double c02 = s01 * s12 - s02 * s11;
    const double c11 = s00 * s22 - s02 * s02;
    const double c12 = s01 * s02 - s00 * s12;
    const double c22 = s00 * s11 - s01 * s01;

    // By AM-GM on positive semi-definite E with tr(S) = 3, det_norm in [0, 1]
    const double det_norm = s00 * c00 + s01 * c01 + s02 * c02;
    if (!(det_norm > 1e-18)) {
        B.setZero();
        return -1.0;
    }

    const double inv_det_norm = 1.0 / det_norm;
    const double factor = inv_det_norm * inv_scale;

    B(0, 0) = c00 * factor;
    B(0, 1) = c01 * factor;
    B(0, 2) = c02 * factor;
    B(1, 0) = B(0, 1);
    B(1, 1) = c11 * factor;
    B(1, 2) = c12 * factor;
    B(2, 0) = B(0, 2);
    B(2, 1) = B(1, 2);
    B(2, 2) = c22 * factor;

    const double norm_s_sq = s00 * s00 + s11 * s11 + s22 * s22 +
                             2.0 * (s01 * s01 + s02 * s02 + s12 * s12);
    const double norm_c_sq = c00 * c00 + c11 * c11 + c22 * c22 +
                             2.0 * (c01 * c01 + c02 * c02 + c12 * c12);

    return (1.0 / 3.0) * std::sqrt(norm_s_sq * norm_c_sq) * inv_det_norm;
}

double build_matrix_and_compute_condition(const GasParticleSystem& gas,
                                          size_t particle_idx, double h,
                                          const Vec3& domain_size,
                                          double max_cond_num,
                                          Eigen::Matrix3d& B) {
    double e00, e01, e02, e11, e12, e22, weight_sum;
    accumulate_moment_tensor(gas, particle_idx, h, domain_size, e00, e01, e02,
                             e11, e12, e22, weight_sum);
    (void)weight_sum;

// #define TIKHONOV_REGULARIZATION
#ifndef TIKHONOV_REGULARIZATION
    (void)max_cond_num;
    return invert_symmetric_and_compute_condition(e00, e01, e02, e11, e12, e22,
                                                  B);
#else
    Eigen::Matrix3d E;
    E << e00, e01, e02, e01, e11, e12, e02, e12, e22;

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(E);
    if (solver.info() != Eigen::Success) {
        B.setZero();
        return -1.0;
    }

    const Eigen::Vector3d evals = solver.eigenvalues();
    const double max_eval = evals(2);  // SelfAdjointEigenSolver sorts ascending
    if (!(max_eval > 0.0)) {
        B.setZero();
        return -1.0;
    }

    // Unregularized Frobenius condition number
    double cond_num = -1.0;
    if (evals(0) > 1e-18 * max_eval) {
        const double norm_e_sq =
            evals(0) * evals(0) + evals(1) * evals(1) + evals(2) * evals(2);
        const double norm_inv_sq = 1.0 / (evals(0) * evals(0)) +
                                   1.0 / (evals(1) * evals(1)) +
                                   1.0 / (evals(2) * evals(2));
        cond_num = (1.0 / 3.0) * std::sqrt(norm_e_sq * norm_inv_sq);
    }

    // Damped Tikhonov filter: lam / (lam^2 + threshold^2)
    const double relative_tolerance_factor =
        (max_cond_num > 1.0) ? (1.0 / max_cond_num) : 1e-2;
    const double threshold = relative_tolerance_factor * max_eval;
    const double threshold_sq = threshold * threshold;
    Eigen::Vector3d inv_evals;
    for (int d = 0; d < 3; ++d) {
        const double lam = std::max(0.0, evals(d));
        inv_evals(d) = lam / (lam * lam + threshold_sq);
    }

    B = solver.eigenvectors() * inv_evals.asDiagonal() *
        solver.eigenvectors().transpose();

    return cond_num;
#endif
}

#endif  // USE_DUAL_METRIC_MFM

}  // namespace

void compute_density_and_h(GasParticleSystem& gas, const Config& config,
                           double softening_length) {
    if (gas.num_particles == 0) return;

    const size_t num_active = gas.get_num_active();
    if (num_active == 0) return;

    const Vec3& domain_size = config.domain_size;
    const double target_N = config.target_neighbors;
    const double tol = config.neighbor_tolerance;
    const int max_iter = config.max_iterations;
#ifndef USE_DUAL_METRIC_MFM
    const double N_cond_crit = config.max_condition_number;
#endif

    const double max_h_cap =
        0.5 * std::min({domain_size.x, domain_size.y, domain_size.z});
    const double min_h_cap =
        std::min(config.min_hsml_fraction * softening_length, max_h_cap);
    gas.min_h_cap = min_h_cap;

    constexpr double sphere_volume_factor = (4.0 / 3.0) * M_PI;

    size_t num_h_clamped = 0;
    size_t num_non_converged = 0;
    bool diagnostic_printed = false;

#pragma omp parallel
    {
        std::vector<double> cached_r;
        cached_r.reserve(256);

        // Baseline Density & Smoothing Length
#pragma omp for schedule(dynamic, 64) \
    reduction(+ : num_h_clamped, num_non_converged)
        for (size_t k = 0; k < num_active; ++k) {
            const size_t i = static_cast<size_t>(gas.active_indices[k]);

            double h_guess = std::clamp(gas.h[i], min_h_cap, max_h_cap);
            double number_density = 0.0;
            double dn_dh = 0.0;
            int num_neighb = 0;
            double effective_neighbors = gas.n_enc_final[i];

            bool h_clamped = false;
            bool is_converged = false;

            double h_low = 0.0;
            double h_high = std::numeric_limits<double>::infinity();
            double cached_h = -1.0;
            int nr_iter = 0;

            for (; nr_iter < max_iter; ++nr_iter) {
                if (h_guess > cached_h) {
                    cached_h = std::min(h_guess * CACHE_PAD_FACTOR, max_h_cap);
                    gather_neighbor_distances(gas, i, cached_h, domain_size,
                                              cached_r);
                }

                evaluate_density_sum_from_cache(
                    h_guess, cached_r, number_density, dn_dh, num_neighb);

                const double h2 = h_guess * h_guess;
                const double h3 = h2 * h_guess;
                effective_neighbors =
                    sphere_volume_factor * h3 * number_density;

                if (std::abs(effective_neighbors - target_N) < tol) {
                    is_converged = true;
                    break;
                }
                if (h_guess <= min_h_cap && effective_neighbors > target_N) {
                    h_clamped = true;
                    is_converged = true;
                    break;
                }
                if (h_guess >= max_h_cap && effective_neighbors < target_N) {
                    h_clamped = true;
                    is_converged = true;
                    break;
                }
                if (nr_iter + 1 == max_iter) {
                    break;
                }

                if (effective_neighbors > target_N) {
                    h_high = h_guess;
                } else {
                    h_low = h_guess;
                }

                const double dN_enc_dh =
                    sphere_volume_factor *
                    (3.0 * h2 * number_density + h3 * dn_dh);
                double h_new = h_guess;

                if (dN_enc_dh > 0.0) {
                    h_new =
                        h_guess - (effective_neighbors - target_N) / dN_enc_dh;
                }

                if (h_new <= h_low || h_new >= h_high || dN_enc_dh <= 0.0) {
                    h_new = std::isinf(h_high) ? (1.26 * h_guess)
                                               : std::sqrt(h_low * h_high);
                }

                h_new = std::clamp(h_new, min_h_cap, max_h_cap);

                // Bracket saturated to floating-point precision
                if (h_new == h_guess) {
                    is_converged = true;
                    break;
                }

                h_guess = h_new;
            }

            gas.h[i] = h_guess;
            gas.rho[i] =
                std::max(gas.mass[i] * number_density, config.density_floor);
            gas.n_enc_final[i] = effective_neighbors;

            const double omega_val =
                (number_density > 0.0)
                    ? (1.0 + (h_guess / (3.0 * number_density)) * dn_dh)
                    : 1.0;
            gas.omega[i] =
                std::clamp(omega_val, config.omega_min, config.omega_max);

            if (h_clamped) num_h_clamped++;
            if (!is_converged) {
                num_non_converged++;
#pragma omp critical(density_non_converged_diag)
                {
                    DebugUtils::print_non_converged_diagnostic(
                        gas, i, h_guess, h_low, h_high, effective_neighbors,
                        target_N, target_N, tol, num_neighb, nr_iter + 1,
                        max_iter, h_clamped, diagnostic_printed);
                }
            }
        }
        // Implicit OpenMP barrier here ensures all h and rho
        // updates are globally visible before Pass 2 reads neighbor rho[j]

// Volume-Weighted MFM Matrix B & Condition Number
#pragma omp for schedule(dynamic, 64)
        for (size_t k = 0; k < num_active; ++k) {
            const size_t i = static_cast<size_t>(gas.active_indices[k]);

#ifdef USE_DUAL_METRIC_MFM
            // Swap DEFAULT_DUAL_METRIC_EPSILON for config.dual_metric_epsilon
            // if you exposed it in Config during Stage 1
            gas.cond_num[i] = build_dual_metric_matrices(
                gas, i, gas.h[i], domain_size, DEFAULT_DUAL_METRIC_EPSILON,
                gas.B_matrix[i], gas.B_face_matrix[i], gas.stencil_quality[i]);
#else
            gas.cond_num[i] = build_matrix_and_compute_condition(
                gas, i, gas.h[i], domain_size, N_cond_crit, gas.B_matrix[i]);
#endif
        }
    }

    gas.diag.clamped_h += num_h_clamped;
    gas.diag.non_converged_h += num_non_converged;

    // Refresh bounding boxes using the finalized smoothing lengths
    LBVH::update_h_and_bboxes(gas.num_particles, gas.pos_x, gas.pos_y,
                              gas.pos_z, gas.h, gas.bvh_nodes);
}

}  // namespace DensitySolver
