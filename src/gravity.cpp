#define ENABLE_GPU_TARGET

#include "gravity.h"

#include <omp.h>

#include <chrono>
#include <cmath>

#include "diagnostics.h"
#include "kernels.h"
#include "math_utils.h"
#include "state.h"
#include "utils.h"

namespace {

#ifdef USE_GPU
#pragma omp declare target
#endif

// Floor for squared distances to prevent 1/r singularities
constexpr double MIN_R2_EPSILON = 1e-24;

inline double compute_pm_taper(double r, double inv_two_r_s,
                               double taper_coeff) {
    double r_scaled = r * inv_two_r_s;
    return std::erfc(r_scaled) +
           (r * taper_coeff) * std::exp(-r_scaled * r_scaled);
}

struct SplineDensityAccumulator {
    double h;
    double search_sq;
    double number_density = 0.0;
    double dn_dh = 0.0;

    inline void operator()(int /*j*/, double /*dx*/, double /*dy*/,
                           double /*dz*/, double r2) {
        if (r2 < search_sq) {
            double r = std::sqrt(r2);
            double W = 0.0;
            double dWdh = 0.0;
            Kernels::cubic_spline(r, h, W, dWdh);
            number_density += W;
            dn_dh += dWdh;
        }
    }
};

struct XiAccumulator {
    const double* loc_m;
    double eps_i;
    double eps_sq;
    double inv_two_r_s;
    bool use_pm;
    double sum_dphi_dh = 0.0;

    inline void operator()(int j, double /*dx*/, double /*dy*/, double /*dz*/,
                           double r2) {
        if (r2 > 0.0 && r2 < eps_sq) {
            double r = std::sqrt(r2 + MIN_R2_EPSILON);
            double term = loc_m[j] * Kernels::gravity_dphi_dh(r, eps_i);
            if (use_pm) {
                term *= std::erfc(r * inv_two_r_s);
            }
            sum_dphi_dh += term;
        }
    }
};

struct GravityForceVisitor {
    const double* loc_m;
    const double* loc_eps;
    const double* loc_xi;
    const uint8_t* loc_type;
    double G;
    double epsilon;
    double search_sq;
    double inv_two_r_s;
    double taper_coeff;
    double eps_i;
    double m_i;
    double xi_i;
    uint8_t type_i;
    bool use_pm;
    bool use_adaptive;

    double ax = 0.0;
    double ay = 0.0;
    double az = 0.0;

    inline void eval_leaf(int j, double dx, double dy, double dz, double r2) {
        if (r2 >= search_sq) return;

        double r = std::sqrt(r2 + MIN_R2_EPSILON);
        double m_j = loc_m[j];
        double eps_j = loc_eps[j];

        double dphi_dr = use_adaptive
                             ? 0.5 * (Kernels::gravity_derivatives(r, eps_i) +
                                      Kernels::gravity_derivatives(r, eps_j))
                             : Kernels::gravity_derivatives(r, epsilon);

        double force_mag_over_r = G * dphi_dr / r;
        if (use_pm) {
            force_mag_over_r *= compute_pm_taper(r, inv_two_r_s, taper_coeff);
        }

        ax += force_mag_over_r * m_j * dx;
        ay += force_mag_over_r * m_j * dy;
        az += force_mag_over_r * m_j * dz;

        if (use_adaptive && type_i == loc_type[j]) {
            double xi_j = loc_xi[j];
            if (xi_i != 0.0 || xi_j != 0.0) {
                double dW_dr_i = (xi_i != 0.0)
                                     ? Kernels::cubic_spline_gradient(r, eps_i)
                                     : 0.0;
                double dW_dr_j = (xi_j != 0.0)
                                     ? Kernels::cubic_spline_gradient(r, eps_j)
                                     : 0.0;

                double corr_over_r =
                    -0.5 * (G / m_i) *
                    (m_i * xi_i * dW_dr_i + m_j * xi_j * dW_dr_j) / r;

                ax += corr_over_r * dx;
                ay += corr_over_r * dy;
                az += corr_over_r * dz;
            }
        }
    }

    inline void eval_monopole(double node_mass, double dx, double dy, double dz,
                              double r2) {
        double r = std::sqrt(r2 + MIN_R2_EPSILON);
        double force_mag_over_r = G / (r2 * r);
        if (use_pm) {
            force_mag_over_r *= compute_pm_taper(r, inv_two_r_s, taper_coeff);
        }
        ax += force_mag_over_r * node_mass * dx;
        ay += force_mag_over_r * node_mass * dy;
        az += force_mag_over_r * node_mass * dz;
    }
};

#ifdef USE_GPU
#pragma omp end declare target
#endif

double compute_species_timestep(size_t n, const double* ax, const double* ay,
                                const double* az, const double* h,
                                bool use_adaptive, double eps_min,
                                double eps_max, double eta) {
    if (n == 0) return std::numeric_limits<double>::infinity();

    if (!use_adaptive || h == nullptr) {
        double max_a_sq = 1e-18;
#pragma omp parallel for reduction(max : max_a_sq) schedule(static)
        for (size_t i = 0; i < n; ++i) {
            double a_sq = ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i];
            if (a_sq > max_a_sq) max_a_sq = a_sq;
        }
        return std::sqrt((2.0 * eta * eps_min) / std::sqrt(max_a_sq));
    }

    double max_a_over_eps = 1e-9;
#pragma omp parallel for reduction(max : max_a_over_eps) schedule(static)
    for (size_t i = 0; i < n; ++i) {
        double eps_i = h[i];
        if (eps_i < eps_min) eps_i = eps_min;
        if (eps_i > eps_max) eps_i = eps_max;

        double a_mag = std::sqrt(ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i]);
        double ratio = a_mag / eps_i;
        if (ratio > max_a_over_eps) max_a_over_eps = ratio;
    }

    return std::sqrt((2.0 * eta) / max_a_over_eps);
}

}  // namespace

void GravitySolver::resize_buffers(size_t required_capacity) {
    if (required_capacity > 0 && required_capacity <= current_capacity) {
        return;
    }

    // Free existing allocations if any
    if (current_capacity > 0) {
        free_buf(u_px);
        free_buf(t_px);
        free_buf(u_py);
        free_buf(t_py);
        free_buf(u_pz);
        free_buf(t_pz);
        free_buf(u_m);
        free_buf(t_m);
        free_buf(u_ax);
        free_buf(u_ay);
        free_buf(u_az);
        free_buf(u_orig_idx);
        free_buf(t_orig_idx);
        free_buf(u_type);
        free_buf(t_type);
        free_buf(u_is_active);
        free_buf(t_is_active);
        free_buf(u_morton);
        free_buf(u_sorted_idx);
        free_buf(u_eps);
        free_buf(t_eps);
        free_buf(u_gradh_fac);
        free_buf(t_gradh_fac);
        free_buf(u_xi);
        free_buf(u_bvh);

        current_capacity = 0;
        current_bvh_capacity = 0;
    }

    if (required_capacity == 0) return;

    // Allocate new buffers
#ifdef USE_GPU
    h_is_active.resize(required_capacity);
#endif

    u_px = alloc_buf<double>(required_capacity);
    t_px = alloc_buf<double>(required_capacity);
    u_py = alloc_buf<double>(required_capacity);
    t_py = alloc_buf<double>(required_capacity);
    u_pz = alloc_buf<double>(required_capacity);
    t_pz = alloc_buf<double>(required_capacity);
    u_m = alloc_buf<double>(required_capacity);
    t_m = alloc_buf<double>(required_capacity);
    u_ax = alloc_buf<double>(required_capacity);
    u_ay = alloc_buf<double>(required_capacity);
    u_az = alloc_buf<double>(required_capacity);
    u_orig_idx = alloc_buf<int>(required_capacity);
    t_orig_idx = alloc_buf<int>(required_capacity);
    u_type = alloc_buf<uint8_t>(required_capacity);
    t_type = alloc_buf<uint8_t>(required_capacity);
    u_is_active = alloc_buf<uint8_t>(required_capacity);
    t_is_active = alloc_buf<uint8_t>(required_capacity);
    u_morton = alloc_buf<uint64_t>(required_capacity);
    u_sorted_idx = alloc_buf<int>(required_capacity);
    u_eps = alloc_buf<double>(required_capacity);
    t_eps = alloc_buf<double>(required_capacity);
    u_gradh_fac = alloc_buf<double>(required_capacity);
    t_gradh_fac = alloc_buf<double>(required_capacity);
    u_xi = alloc_buf<double>(required_capacity);

    size_t required_nodes = 2 * required_capacity - 1;
    u_bvh = alloc_buf<BVHNode>(required_nodes);

    current_capacity = required_capacity;
    current_bvh_capacity = required_nodes;
}

void GravitySolver::compute_dm_density_and_h(DMParticleSystem& dm,
                                             const Config& config,
                                             Diagnostics& diag) {
    if (!config.use_adaptive_softening_dm || dm.num_particles == 0) return;

    auto start_dens = std::chrono::high_resolution_clock::now();
    const size_t n_dm = dm.num_particles;
    resize_buffers(n_dm);

    double *loc_u_px = u_px, *loc_u_py = u_py, *loc_u_pz = u_pz, *loc_u_m = u_m,
           *loc_u_h = u_eps;
    double *loc_t_px = t_px, *loc_t_py = t_py, *loc_t_pz = t_pz, *loc_t_m = t_m,
           *loc_t_h = t_eps;
    int *loc_u_orig_idx = u_orig_idx, *loc_t_orig_idx = t_orig_idx,
        *loc_u_sorted_idx = u_sorted_idx;
    BVHNode* loc_bvh = u_bvh;

    double* loc_dm_px = dm.pos_x.data();
    double* loc_dm_py = dm.pos_y.data();
    double* loc_dm_pz = dm.pos_z.data();
    double* loc_dm_m = dm.mass.data();
    double* loc_dm_h = dm.h.data();
    double* loc_dm_rho = dm.rho.data();
    double* loc_dm_omega = dm.omega.data();

    // Upload DM positions, mass, and previous h guess
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(             \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx)     \
    map(to : loc_dm_px[0 : n_dm], loc_dm_py[0 : n_dm], loc_dm_pz[0 : n_dm], \
            loc_dm_m[0 : n_dm], loc_dm_h[0 : n_dm])
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_dm; ++i) {
        loc_u_px[i] = loc_dm_px[i];
        loc_u_py[i] = loc_dm_py[i];
        loc_u_pz[i] = loc_dm_pz[i];
        loc_u_m[i] = loc_dm_m[i];
        loc_u_h[i] = loc_dm_h[i];
        loc_u_orig_idx[i] = static_cast<int>(i);
    }

    // Build DM-only Morton order & LBVH
    LBVH::compute_morton_and_sort_indices(lbvh_ws, n_dm, config.domain_size,
                                          loc_u_px, loc_u_py, loc_u_pz,
                                          u_morton, u_sorted_idx);

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(               \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx,       \
            loc_u_sorted_idx, loc_t_px, loc_t_py, loc_t_pz, loc_t_m, loc_t_h, \
            loc_t_orig_idx)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_dm; ++i) {
        int idx = loc_u_sorted_idx[i];
        loc_t_px[i] = loc_u_px[idx];
        loc_t_py[i] = loc_u_py[idx];
        loc_t_pz[i] = loc_u_pz[idx];
        loc_t_m[i] = loc_u_m[idx];
        loc_t_h[i] = loc_u_h[idx];
        loc_t_orig_idx[i] = loc_u_orig_idx[idx];
    }

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(         \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx, \
            loc_t_px, loc_t_py, loc_t_pz, loc_t_m, loc_t_h, loc_t_orig_idx)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_dm; ++i) {
        loc_u_px[i] = loc_t_px[i];
        loc_u_py[i] = loc_t_py[i];
        loc_u_pz[i] = loc_t_pz[i];
        loc_u_m[i] = loc_t_m[i];
        loc_u_h[i] = loc_t_h[i];
        loc_u_orig_idx[i] = loc_t_orig_idx[i];
    }

    LBVH::build_topology_and_aggregate(lbvh_ws, n_dm, loc_u_px, loc_u_py,
                                       loc_u_pz, loc_u_m, nullptr, u_morton,
                                       loc_bvh);

    // GPU Newton-Raphson + Bisection density/h solver
    const Vec3 domain_size = config.domain_size;
    const double target_N = config.target_neighbors;
    const double tol = config.neighbor_tolerance;
    const int max_iter = config.max_iterations;
    const double min_h_cap = config.min_hsml_fraction * softening_length;
    const double max_h_cap = 0.5 * config.domain_size_1d;
    const double omega_min = config.omega_min;
    const double omega_max = config.omega_max;
    constexpr double sphere_volume_factor = (4.0 / 3.0) * M_PI;

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(           \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx,   \
            loc_bvh) map(from : loc_dm_h[0 : n_dm], loc_dm_rho[0 : n_dm], \
                             loc_dm_omega[0 : n_dm])
#else
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (size_t i = 0; i < n_dm; ++i) {
        double p1_x = loc_u_px[i], p1_y = loc_u_py[i], p1_z = loc_u_pz[i];
        double h_guess = loc_u_h[i];
        if (h_guess < min_h_cap) h_guess = min_h_cap;
        if (h_guess > max_h_cap) h_guess = max_h_cap;

        double h_low = 0.0;
        double h_high = 1e300;
        double final_h = h_guess;
        double final_n = 0.0;
        double final_dn_dh = 0.0;

        for (int nr_iter = 0; nr_iter < max_iter; ++nr_iter) {
            const double search_sq = h_guess * h_guess;

            const auto eval =
                LBVH::traverse(loc_bvh, loc_u_px, loc_u_py, loc_u_pz, p1_x,
                               p1_y, p1_z, search_sq, domain_size,
                               SplineDensityAccumulator{h_guess, search_sq});

            // Always commit a consistent (h, n, dn/dh) triplet together
            final_h = h_guess;
            final_n = eval.number_density;
            final_dn_dh = eval.dn_dh;

            const double h2 = h_guess * h_guess;
            const double h3 = h2 * h_guess;
            const double effective_neighbors =
                sphere_volume_factor * h3 * final_n;

            // Exit 1: Converged within neighbor tolerance
            if (std::abs(effective_neighbors - target_N) < tol) break;
            // Exit 2: Clamped at min_h_cap (cannot shrink h further)
            if (h_guess <= min_h_cap && effective_neighbors > target_N) break;
            // Exit 3: Clamped at max_h_cap (cannot grow h further)
            if (h_guess >= max_h_cap && effective_neighbors < target_N) break;
            // Exit 4: Final iteration reached; keep the evaluated triplet
            if (nr_iter + 1 == max_iter) break;

            if (effective_neighbors > target_N)
                h_high = h_guess;
            else
                h_low = h_guess;

            const double dN_enc_dh =
                sphere_volume_factor * (3.0 * h2 * final_n + h3 * final_dn_dh);
            double h_new = h_guess;

            if (dN_enc_dh > 0.0) {
                h_new = h_guess - (effective_neighbors - target_N) / dN_enc_dh;
            }

            if (h_new <= h_low || h_new >= h_high || dN_enc_dh <= 0.0) {
                h_new = (h_high > 1e299) ? (1.26 * h_guess)
                                         : std::sqrt(h_low * h_high);
            }

            if (h_new > max_h_cap) h_new = max_h_cap;
            if (h_new < min_h_cap) h_new = min_h_cap;

            // Exit 5: Step saturated against cap or precision limit
            if (h_new == h_guess) break;

            h_guess = h_new;
        }

        uint8_t h_clamped =
            (final_h <= min_h_cap || final_h >= max_h_cap) ? 1 : 0;
        double omega_val =
            (!h_clamped && final_n > 0.0)
                ? (1.0 + (final_h / (3.0 * final_n)) * final_dn_dh)
                : 1.0;
        if (omega_val < omega_min) omega_val = omega_min;
        if (omega_val > omega_max) omega_val = omega_max;

        int orig = loc_u_orig_idx[i];
        loc_dm_h[orig] = final_h;
        loc_dm_rho[orig] = loc_u_m[i] * final_n;
        loc_dm_omega[orig] = omega_val;
    }

    auto end_dens = std::chrono::high_resolution_clock::now();
    diag.add_prof_time(GPUProfRegion::Dens,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           end_dens - start_dens)
                           .count());
}

void GravitySolver::pack_species(size_t n, size_t offset, uint8_t type,
                                 const double* px, const double* py,
                                 const double* pz, const double* m,
                                 const uint8_t* is_active, const double* h,
                                 const double* rho, const double* omega,
                                 bool use_adaptive, double eps_min,
                                 double eps_max) {
    if (n == 0) return;

    double *loc_u_px = u_px, *loc_u_py = u_py, *loc_u_pz = u_pz, *loc_u_m = u_m;
    int* loc_u_orig_idx = u_orig_idx;
    uint8_t *loc_u_type = u_type, *loc_u_is_active = u_is_active;
    double *loc_u_eps = u_eps, *loc_u_gradh_fac = u_gradh_fac;

    if (use_adaptive && h && rho && omega) {
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(            \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type, \
            loc_u_is_active, loc_u_eps, loc_u_gradh_fac)                   \
    map(to : px[0 : n], py[0 : n], pz[0 : n], m[0 : n], is_active[0 : n],  \
            h[0 : n], rho[0 : n], omega[0 : n])
#else
#pragma omp parallel for schedule(static)
#endif
        for (size_t i = 0; i < n; ++i) {
            size_t dst = offset + i;
            loc_u_px[dst] = px[i];
            loc_u_py[dst] = py[i];
            loc_u_pz[dst] = pz[i];
            loc_u_m[dst] = m[i];
            loc_u_orig_idx[dst] = static_cast<int>(i);
            loc_u_type[dst] = type;
            loc_u_is_active[dst] = is_active[i];

            double h_i = h[i];
            double eps_val = eps_min;
            double gradh_fac = 0.0;
            if (h_i <= eps_min) {
                eps_val = eps_min;
            } else if (h_i >= eps_max) {
                eps_val = eps_max;
            } else {
                eps_val = h_i;
                gradh_fac = (m[i] * h_i) / (3.0 * rho[i] * omega[i]);
            }
            loc_u_eps[dst] = eps_val;
            loc_u_gradh_fac[dst] = gradh_fac;
        }
    } else {
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(            \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type, \
            loc_u_is_active, loc_u_eps, loc_u_gradh_fac)                   \
    map(to : px[0 : n], py[0 : n], pz[0 : n], m[0 : n], is_active[0 : n])
#else
#pragma omp parallel for schedule(static)
#endif
        for (size_t i = 0; i < n; ++i) {
            size_t dst = offset + i;
            loc_u_px[dst] = px[i];
            loc_u_py[dst] = py[i];
            loc_u_pz[dst] = pz[i];
            loc_u_m[dst] = m[i];
            loc_u_orig_idx[dst] = static_cast<int>(i);
            loc_u_type[dst] = type;
            loc_u_is_active[dst] = is_active[i];
            loc_u_eps[dst] = eps_min;
            loc_u_gradh_fac[dst] = 0.0;
        }
    }
}

void GravitySolver::unpack_species_accels(size_t n, uint8_t type, double* ax,
                                          double* ay, double* az,
                                          const int* loc_active_idx,
                                          size_t n_active) {
    if (n == 0) return;

    double *loc_u_ax = u_ax, *loc_u_ay = u_ay, *loc_u_az = u_az;
    int* loc_u_orig_idx = u_orig_idx;
    uint8_t* loc_u_type = u_type;

#ifdef USE_GPU
#pragma omp target teams distribute parallel for map(tofrom : ax[0 : n],       \
                                                         ay[0 : n], az[0 : n]) \
    is_device_ptr(loc_u_ax, loc_u_ay, loc_u_az, loc_u_orig_idx, loc_u_type)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t k = 0; k < n_active; ++k) {
        size_t i = loc_active_idx[k];
        if (loc_u_type[i] == type) {
            int orig = loc_u_orig_idx[i];
            ax[orig] += loc_u_ax[i];
            ay[orig] += loc_u_ay[i];
            az[orig] += loc_u_az[i];
        }
    }
}

void GravitySolver::prepare_arrays(DMParticleSystem& dm, GasParticleSystem& gas,
                                   StarParticleSystem& stars,
                                   const Config& config, Diagnostics& diag) {
    size_t n_dm = dm.num_particles;
    size_t n_gas = gas.num_particles;
    size_t n_stars = stars.num_particles;
    size_t n_total = n_dm + n_gas + n_stars;

    if (n_total == 0) return;

    auto t_start = std::chrono::high_resolution_clock::now();

    resize_buffers(n_total);

    // Extract all class members to local stack variables for OpenMP
    double *loc_u_px = u_px, *loc_u_py = u_py, *loc_u_pz = u_pz, *loc_u_m = u_m;
    double *loc_u_ax = u_ax, *loc_u_ay = u_ay, *loc_u_az = u_az;
    int *loc_u_orig_idx = u_orig_idx, *loc_u_sorted_idx = u_sorted_idx;
    uint8_t *loc_u_type = u_type, *loc_u_is_active = u_is_active;

    double *loc_t_px = t_px, *loc_t_py = t_py, *loc_t_pz = t_pz, *loc_t_m = t_m;
    int* loc_t_orig_idx = t_orig_idx;
    uint8_t *loc_t_type = t_type, *loc_t_is_active = t_is_active;

    double *loc_u_eps = u_eps, *loc_t_eps = t_eps;
    double *loc_u_gradh_fac = u_gradh_fac, *loc_t_gradh_fac = t_gradh_fac;

    // Zero out the accelerations on the GPU for the current step
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        loc_u_ax, loc_u_ay, loc_u_az)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_total; ++i) {
        loc_u_ax[i] = 0.0;
        loc_u_ay[i] = 0.0;
        loc_u_az[i] = 0.0;
    }

    const bool use_adaptive_gas = config.use_adaptive_softening_gas;
    const bool use_adaptive_dm = config.use_adaptive_softening_dm;
    const double eps_min = softening_length;
    const double eps_max = config.use_pm
                               ? std::sqrt(config.cutoff_radius_squared)
                               : std::numeric_limits<double>::infinity();

    const double max_h_cap = 0.5 * config.domain_size_1d;
    const double dm_min_h_cap = config.min_hsml_fraction * softening_length;
    const double gas_min_h_cap =
        (gas.min_h_cap > 0.0) ? gas.min_h_cap : dm_min_h_cap;

    const double eps_min_dm = std::max(eps_min, dm_min_h_cap);
    const double eps_max_dm = std::min(eps_max, max_h_cap);

    const double eps_min_gas = std::max(eps_min, gas_min_h_cap);
    const double eps_max_gas = std::min(eps_max, max_h_cap);

    // On-Device Concatenation
    // Map the CPU particle arrays to the device temporarily to build the
    // unified arrays
    pack_species(n_dm, 0, 0, dm.pos_x.data(), dm.pos_y.data(), dm.pos_z.data(),
                 dm.mass.data(), dm.is_active.data(), dm.h.data(),
                 dm.rho.data(), dm.omega.data(), use_adaptive_dm, eps_min_dm,
                 eps_max_dm);

    pack_species(n_gas, n_dm, 1, gas.pos_x.data(), gas.pos_y.data(),
                 gas.pos_z.data(), gas.mass.data(), gas.is_active.data(),
                 gas.h.data(), gas.rho.data(), gas.omega.data(),
                 use_adaptive_gas, eps_min_gas, eps_max_gas);

    pack_species(n_stars, n_dm + n_gas, 2, stars.pos_x.data(),
                 stars.pos_y.data(), stars.pos_z.data(), stars.mass.data(),
                 stars.is_active.data(), nullptr, nullptr, nullptr, false,
                 eps_min, eps_max);

    auto t_transfer = std::chrono::high_resolution_clock::now();

    // Run Morton generation
    LBVH::compute_morton_and_sort_indices(lbvh_ws, n_total, config.domain_size,
                                          loc_u_px, loc_u_py, loc_u_pz,
                                          u_morton, u_sorted_idx);

// Permute into temporary device arrays
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(              \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type,   \
            loc_u_is_active, loc_u_sorted_idx, loc_t_px, loc_t_py, loc_t_pz, \
            loc_t_m, loc_t_orig_idx, loc_t_type, loc_t_is_active, loc_u_eps, \
            loc_t_eps, loc_u_gradh_fac, loc_t_gradh_fac)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_total; ++i) {
        int idx = loc_u_sorted_idx[i];
        loc_t_px[i] = loc_u_px[idx];
        loc_t_py[i] = loc_u_py[idx];
        loc_t_pz[i] = loc_u_pz[idx];
        loc_t_m[i] = loc_u_m[idx];
        loc_t_orig_idx[i] = loc_u_orig_idx[idx];
        loc_t_type[i] = loc_u_type[idx];
        loc_t_is_active[i] = loc_u_is_active[idx];
        loc_t_eps[i] = loc_u_eps[idx];
        loc_t_gradh_fac[i] = loc_u_gradh_fac[idx];
    }

// Copy back to the persistent device arrays
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(                \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type,     \
            loc_u_is_active, loc_t_px, loc_t_py, loc_t_pz, loc_t_m,            \
            loc_t_orig_idx, loc_t_type, loc_t_is_active, loc_u_eps, loc_t_eps, \
            loc_u_gradh_fac, loc_t_gradh_fac)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < n_total; ++i) {
        loc_u_px[i] = loc_t_px[i];
        loc_u_py[i] = loc_t_py[i];
        loc_u_pz[i] = loc_t_pz[i];
        loc_u_m[i] = loc_t_m[i];
        loc_u_orig_idx[i] = loc_t_orig_idx[i];
        loc_u_type[i] = loc_t_type[i];
        loc_u_is_active[i] = loc_t_is_active[i];
        loc_u_eps[i] = loc_t_eps[i];
        loc_u_gradh_fac[i] = loc_t_gradh_fac[i];
    }

    // Call the device-side builder
    LBVH::build_topology_and_aggregate(lbvh_ws, n_total, loc_u_px, loc_u_py,
                                       loc_u_pz, loc_u_m, loc_u_eps, u_morton,
                                       u_bvh);

#ifdef USE_GPU
    const uint8_t* host_active = u_is_active;
    if (is_gpu_offload_active()) {
        omp_target_memcpy(h_is_active.data(), u_is_active,
                          n_total * sizeof(uint8_t), 0, 0,
                          omp_get_initial_device(), omp_get_default_device());
        host_active = h_is_active.data();
    }
#else
    const uint8_t* host_active = u_is_active;
#endif

    // Rebuild the dense array sequentially to preserve Morton spatial locality
    u_active_indices.clear();
    for (size_t i = 0; i < n_total; ++i) {
        if (host_active[i]) u_active_indices.push_back(i);
    }

    auto t_tree = std::chrono::high_resolution_clock::now();

    // Log the times to diagnostics
    diag.add_prof_time(GPUProfRegion::Transf,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           t_transfer - t_start)
                           .count());
    diag.add_prof_time(GPUProfRegion::Tree,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           t_tree - t_transfer)
                           .count());
}

// Map accelerations back to native structures
void GravitySolver::map_results(DMParticleSystem& dm, GasParticleSystem& gas,
                                StarParticleSystem& stars, Diagnostics& diag) {
    size_t n_active = u_active_indices.size();
    if (n_active == 0) return;

    const bool dm_has_active = (dm.get_num_active() > 0);
    const bool gas_has_active = (gas.get_num_active() > 0);
    const bool stars_has_active = (stars.get_num_active() > 0);
    if (!dm_has_active && !gas_has_active && !stars_has_active) return;
    int* loc_active_idx = u_active_indices.data();

    auto start_return = std::chrono::high_resolution_clock::now();
#ifdef USE_GPU
#pragma omp target data map(to : loc_active_idx[0 : n_active])
#endif
    {
        if (dm_has_active) {
            unpack_species_accels(dm.num_particles, 0, dm.acc_x.data(),
                                  dm.acc_y.data(), dm.acc_z.data(),
                                  loc_active_idx, n_active);
        }

        if (gas_has_active) {
            unpack_species_accels(gas.num_particles, 1, gas.acc_x.data(),
                                  gas.acc_y.data(), gas.acc_z.data(),
                                  loc_active_idx, n_active);
        }

        if (stars_has_active) {
            unpack_species_accels(stars.num_particles, 2, stars.acc_x.data(),
                                  stars.acc_y.data(), stars.acc_z.data(),
                                  loc_active_idx, n_active);
        }
    }

    auto end_return = std::chrono::high_resolution_clock::now();
    diag.add_prof_time(GPUProfRegion::Ret,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           end_return - start_return)
                           .count());
}

void GravitySolver::add_pp_accel(DMParticleSystem& dm, GasParticleSystem& gas,
                                 StarParticleSystem& stars, double a,
                                 const Config& config, Diagnostics& diag) {
    size_t n_dm = dm.num_particles;
    size_t n_gas = gas.num_particles;
    size_t n_stars = stars.num_particles;
    size_t n_total = n_dm + n_gas + n_stars;

    if (n_total == 0) return;

    prepare_arrays(dm, gas, stars, config, diag);

    size_t n_active = u_active_indices.size();
    if (n_active == 0) return;

    // Shared Force Constants
    const Vec3 domain_size = config.domain_size;
    const double G = config.G / (a * a * a);
    const double r_s = config.pm_smoothing_cells * config.cell_size;
    const bool use_pm = config.use_pm;
    const double epsilon = softening_length;
    const double search_sq = use_pm ? config.cutoff_radius_squared
                                    : std::numeric_limits<double>::infinity();
    const double inv_two_r_s = 1.0 / (2.0 * r_s);
    const double taper_coeff = 1.0 / (std::sqrt(M_PI) * r_s);
    const bool use_adaptive =
        config.use_adaptive_softening_gas || config.use_adaptive_softening_dm;
    const double theta_sq =
        config.tree_opening_angle * config.tree_opening_angle;

    // Raw pointers for GPU Offload
    int* loc_active_idx = u_active_indices.data();
    double* loc_px = u_px;
    double* loc_py = u_py;
    double* loc_pz = u_pz;
    double* loc_m = u_m;
    double* loc_ax = u_ax;
    double* loc_ay = u_ay;
    double* loc_az = u_az;
    BVHNode* loc_bvh = u_bvh;
    double* loc_eps = u_eps;
    double* loc_gradh_fac = u_gradh_fac;
    double* loc_xi = u_xi;
    uint8_t* loc_type = u_type;

    auto start_compute = std::chrono::high_resolution_clock::now();

    if (use_adaptive) {
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(        \
        loc_px, loc_py, loc_pz, loc_m, loc_eps, loc_gradh_fac, loc_xi, \
            loc_bvh)
#else
#pragma omp parallel for schedule(dynamic, 64)
#endif
        for (size_t i = 0; i < n_total; ++i) {
            double fac = loc_gradh_fac[i];
            if (fac == 0.0) {
                loc_xi[i] = 0.0;
                continue;
            }

            double p1_x = loc_px[i], p1_y = loc_py[i], p1_z = loc_pz[i];
            double eps_i = loc_eps[i];
            double eps_sq = eps_i * eps_i;

            const auto res = LBVH::traverse(
                loc_bvh, loc_px, loc_py, loc_pz, p1_x, p1_y, p1_z, eps_sq,
                domain_size,
                XiAccumulator{loc_m, eps_i, eps_sq, inv_two_r_s, use_pm});

            loc_xi[i] = fac * res.sum_dphi_dh;
        }
    }

#ifdef USE_GPU
#pragma omp target teams distribute parallel for map(                      \
        to : loc_active_idx[0 : n_active])                                 \
    is_device_ptr(loc_px, loc_py, loc_pz, loc_m, loc_eps, loc_bvh, loc_ax, \
                      loc_ay, loc_az, loc_xi, loc_type)
#else
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (size_t k = 0; k < n_active; ++k) {
        size_t i = loc_active_idx[k];

        double p1_x = loc_px[i], p1_y = loc_py[i], p1_z = loc_pz[i];
        double eps_i = loc_eps[i];
        double m_i = loc_m[i];
        double xi_i = use_adaptive ? loc_xi[i] : 0.0;
        uint8_t type_i = loc_type[i];

        const auto acc = LBVH::traverse_tree(
            loc_bvh, loc_px, loc_py, loc_pz, p1_x, p1_y, p1_z, eps_i, search_sq,
            theta_sq, domain_size,
            GravityForceVisitor{loc_m, loc_eps, loc_xi, loc_type, G, epsilon,
                                search_sq, inv_two_r_s, taper_coeff, eps_i, m_i,
                                xi_i, type_i, use_pm, use_adaptive});

        loc_ax[i] += acc.ax;
        loc_ay[i] += acc.ay;
        loc_az[i] += acc.az;
    }

    auto end_compute = std::chrono::high_resolution_clock::now();
    diag.add_prof_time(GPUProfRegion::Compute,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           end_compute - start_compute)
                           .count());
}

double GravitySolver::get_timestep(const DMParticleSystem& dm,
                                   const GasParticleSystem& gas,
                                   const StarParticleSystem& stars,
                                   const Config& config) const {
    const double eps_min = softening_length;
    const double eps_max = config.use_pm
                               ? std::sqrt(config.cutoff_radius_squared)
                               : std::numeric_limits<double>::infinity();
    const double eta = config.gravity_accuracy_eta;

    double dt_min = compute_species_timestep(
        dm.num_particles, dm.acc_x.data(), dm.acc_y.data(), dm.acc_z.data(),
        dm.h.data(), config.use_adaptive_softening_dm, eps_min, eps_max, eta);

    dt_min = std::min(
        dt_min, compute_species_timestep(
                    gas.num_particles, gas.acc_x.data(), gas.acc_y.data(),
                    gas.acc_z.data(), gas.h.data(),
                    config.use_adaptive_softening_gas, eps_min, eps_max, eta));

    dt_min = std::min(
        dt_min, compute_species_timestep(
                    stars.num_particles, stars.acc_x.data(), stars.acc_y.data(),
                    stars.acc_z.data(), nullptr, false, eps_min, eps_max, eta));

    return dt_min;
}

void GravitySolver::update_softening(double a, const Config& config) {
    double cap_a = config.softening_cap_a;
    double current_comoving_softening = config.base_comoving_softening;

    if (a > cap_a && config.expanding_universe) {
        // Shrink comoving softening so physical softening stays constant
        current_comoving_softening =
            config.base_comoving_softening * (cap_a / a);
    }
    softening_length = current_comoving_softening;
}

void GravitySolver::reset_accels(SimState& state, const Config& config) const {
    state.for_each_species([](ParticleBase& p) { p.reset_active_accels(); });
}
void GravitySolver::seed_accels_from_pm(SimState& state) const {
    state.for_each_species(
        [](ParticleBase& p) { p.seed_active_accels_from_pm(); });
}

GravitySolver::GravitySolver() {}

GravitySolver::~GravitySolver() { resize_buffers(0); }
