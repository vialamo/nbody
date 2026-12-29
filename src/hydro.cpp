#include "hydro.h"

#include <omp.h>

#include <cstring>

#include "config.h"
#include "cosmology.h"
#include "debug_utils.h"
#include "gas.h"
#include "kernels.h"
#include "math_utils.h"
#include "riemann.h"
#include "thermodynamics.h"

namespace HydroSolver {

namespace {  // Anonymous namespace for internal hydro helpers

// Floor for squared distances to prevent division-by-zero
// when computing face normal vectors between overlapping particles
constexpr double MIN_R2_EPSILON = 1e-24;

// Fast atomic max using Compare-and-Swap (CAS) to avoid OpenMP lock
// overhead
inline void atomic_update_max(double* address, double val) {
    uint64_t* addr_as_int = reinterpret_cast<uint64_t*>(address);
    uint64_t old_val_int = *addr_as_int;
    uint64_t new_val_int;
    std::memcpy(&new_val_int, &val, sizeof(double));

    while (true) {
        // Interpret the current integer bit-pattern as a double
        double old_val_double;
        std::memcpy(&old_val_double, &old_val_int, sizeof(double));

        // If the value in memory is already >= our new value, we are done
        if (old_val_double >= val) {
            break;
        }

        // Attempt the swap.
        // If successful, actual_old_int == old_val_int, and we break.
        // If it fails, actual_old_int gets the newest value written by the
        // other thread
        uint64_t actual_old_int =
            __sync_val_compare_and_swap(addr_as_int, old_val_int, new_val_int);

        if (actual_old_int == old_val_int) {
            break;
        }

        // Swap failed because another thread updated it.
        // Update our local state to the new reality and loop again
        old_val_int = actual_old_int;
    }
}

// Computes the maximum signal velocity between two particles and updates
// their cached maximums using lock-free atomics for the CFL timestep
// condition
inline void update_signal_velocities(const Reconstruction::ParticleState& p_i,
                                     const Reconstruction::ParticleState& p_j,
                                     double dx, double dy, double dz, double r2,
                                     double gamma, double& v_sig_max_i,
                                     double& v_sig_max_j) {
    double r = std::sqrt(r2);

    // Comoving sound speeds
    double c_i = std::sqrt(gamma * p_i.pressure / p_i.rho);
    double c_j = std::sqrt(gamma * p_j.pressure / p_j.rho);

    // Comoving relative velocities
    double dvx = p_j.vel.x() - p_i.vel.x();
    double dvy = p_j.vel.y() - p_i.vel.y();
    double dvz = p_j.vel.z() - p_i.vel.z();

    double dv_dot_dx = dvx * dx + dvy * dy + dvz * dz;
    double v_sig_ij = c_i + c_j;

    if (dv_dot_dx < 0.0) {
        v_sig_ij -= dv_dot_dx / r;
    }

    // Update particle i and j using the atomic CAS
    atomic_update_max(&v_sig_max_i, v_sig_ij);
    atomic_update_max(&v_sig_max_j, v_sig_ij);
}
}  // end anonymous namespace

// Compute the least-squares matrix gradients for all primitive variables
void compute_gradients(GasParticleSystem& gas, const Config& config) {
    if (gas.num_particles == 0) return;
    const Vec3& domain_size = config.domain_size;
#ifndef USE_DUAL_METRIC_MFM
    const double max_condition_number = config.max_condition_number;
#endif
    size_t step_ill_conditioned = 0;

    size_t num_active = gas.get_num_active();
    if (num_active == 0) return;

    Reconstruction::FluidStateArrays system_data{gas.pos_x.data(),
                                                 gas.pos_y.data(),
                                                 gas.pos_z.data(),
                                                 gas.vel_x_pred.data(),
                                                 gas.vel_y_pred.data(),
                                                 gas.vel_z_pred.data(),
                                                 gas.mass.data(),
                                                 gas.rho.data(),
                                                 gas.pressure_pred.data(),
                                                 gas.h.data(),
                                                 gas.cond_num.data(),
                                                 gas.omega.data()
#ifdef USE_DUAL_METRIC_MFM
                                                     ,
                                                 gas.stencil_quality.data()
#endif
    };

#pragma omp parallel reduction(+ : step_ill_conditioned)
    {
        // Declare the reusable buffer once per thread
        std::vector<Reconstruction::NeighborInfo> neighbors;
        neighbors.reserve(256);

#pragma omp for schedule(dynamic, 64)
        for (size_t k = 0; k < num_active; ++k) {
            size_t i = gas.active_indices[k];
            neighbors.clear();
            double local_max_rel_ke = 0.0;
            double search_sq = gas.h[i] * gas.h[i];
            double p1_x = gas.pos_x[i];
            double p1_y = gas.pos_y[i];
            double p1_z = gas.pos_z[i];

            LBVH::traverse(
                gas.bvh_nodes.data(), gas.pos_x.data(), gas.pos_y.data(),
                gas.pos_z.data(), p1_x, p1_y, p1_z, search_sq, domain_size,
                [&](int j, double dx, double dy, double dz, double r2) {
                    if ((r2 < gas.h[i] * gas.h[i] ||
                         r2 < gas.h[j] * gas.h[j]) &&
                        r2 > MIN_R2_EPSILON) {
                        if (config.entropy_switch_akin > 0.0) {
                            const double dvx =
                                system_data.vel_x[j] - system_data.vel_x[i];
                            const double dvy =
                                system_data.vel_y[j] - system_data.vel_y[i];
                            const double dvz =
                                system_data.vel_z[j] - system_data.vel_z[i];
                            const double rel_v2 =
                                dvx * dvx + dvy * dvy + dvz * dvz;
                            local_max_rel_ke =
                                std::max(local_max_rel_ke, 0.5 * rel_v2);
                        }
                        if (r2 < gas.h[i] * gas.h[i]) {
                            neighbors.push_back({j, dx, dy, dz, std::sqrt(r2)});
                        }
                    }
                });

            gas.max_rel_ke[i] = local_max_rel_ke;

#ifdef USE_DUAL_METRIC_MFM
            const bool ill_conditioned = false;
#else
            const bool ill_conditioned =
                (gas.cond_num[i] < 0.0 ||
                 gas.cond_num[i] > max_condition_number);
#endif

            Reconstruction::ParticleGradients grads =
                Reconstruction::compute_single_particle_gradients(
                    i, neighbors.data(), neighbors.size(), system_data,
                    gas.B_matrix[i], ill_conditioned, config);

            // Map results back
            gas.grad_rho[i] = grads.grad_rho;
            gas.grad_p[i] = grads.grad_p;
            gas.grad_vx[i] = grads.grad_vx;
            gas.grad_vy[i] = grads.grad_vy;
            gas.grad_vz[i] = grads.grad_vz;

            if (config.enable_metal_diffusion && !ill_conditioned &&
                gas.rho[i] > config.density_floor) {
                const double third_div_v =
                    (grads.grad_vx.x() + grads.grad_vy.y() +
                     grads.grad_vz.z()) /
                    3.0;
                const SymMatrix3d shear{
                    grads.grad_vx.x() - third_div_v,
                    grads.grad_vy.y() - third_div_v,
                    grads.grad_vz.z() - third_div_v,
                    0.5 * (grads.grad_vx.y() + grads.grad_vy.x()),
                    0.5 * (grads.grad_vx.z() + grads.grad_vz.x()),
                    0.5 * (grads.grad_vy.z() + grads.grad_vz.y())};

                const double s_norm =
                    std::sqrt(2.0 * shear.frobenius_norm_sq());
                const double h_tilde_sq =
                    std::pow(gas.mass[i] / gas.rho[i], 2.0 / 3.0);

                gas.diff_coeff[i] =
                    config.metal_diffusion_coeff * s_norm * h_tilde_sq;
            } else {
                gas.diff_coeff[i] = 0.0;
            }

            if (ill_conditioned) {
                step_ill_conditioned++;
            }
        }
    }
    gas.diag.ill_conditioned += step_ill_conditioned;
}

// Solve the Riemann problem between neighbors and update hydro_acc
void compute_forces(GasParticleSystem& gas, const Config& config, double a) {
    if (gas.num_particles == 0) return;
    const Vec3& domain_size = config.domain_size;
#ifndef USE_DUAL_METRIC_MFM
    const double max_condition_number = config.max_condition_number;
#endif

    size_t num_active = gas.get_num_active();
    if (num_active == 0) return;

    // Reset accumulators
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = gas.active_indices[k];
        gas.hydro_acc_x[i] = 0.0;
        gas.hydro_acc_y[i] = 0.0;
        gas.hydro_acc_z[i] = 0.0;
        gas.v_sig_max[i] = 0.0;
    }

    size_t step_sph_fallbacks = 0;
    size_t riemann_failed_cases = 0;

    const double pressure_floor = Thermodynamics::get_pressure_floor(a, config);

#pragma omp parallel for schedule(dynamic, 64) \
    reduction(+ : step_sph_fallbacks, riemann_failed_cases)
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = gas.active_indices[k];

        Reconstruction::ParticleState p_i;
        p_i.pos = Eigen::Vector3d(gas.pos_x[i], gas.pos_y[i], gas.pos_z[i]);
        p_i.mass = gas.mass[i];
        p_i.rho = gas.rho[i];
        p_i.h = gas.h[i];
        p_i.omega = gas.omega[i];
        p_i.vel = Eigen::Vector3d(gas.vel_x_pred[i], gas.vel_y_pred[i],
                                  gas.vel_z_pred[i]);
        p_i.pressure = gas.pressure_pred[i];

        // Build the isolated state proxy for particle i
        Reconstruction::ParticleGradients grad_i;
        grad_i.grad_rho = gas.grad_rho[i];
        grad_i.grad_p = gas.grad_p[i];
        grad_i.grad_vx = gas.grad_vx[i];
        grad_i.grad_vy = gas.grad_vy[i];
        grad_i.grad_vz = gas.grad_vz[i];
#ifdef USE_DUAL_METRIC_MFM
        grad_i.ill_conditioned = false;
#else
        grad_i.ill_conditioned =
            (gas.cond_num[i] < 0.0 || gas.cond_num[i] > max_condition_number);
#endif

        double search_sq = p_i.h * p_i.h;
        LBVH::traverse(
            gas.bvh_nodes.data(), gas.pos_x.data(), gas.pos_y.data(),
            gas.pos_z.data(), p_i.pos.x(), p_i.pos.y(), p_i.pos.z(), search_sq,
            domain_size,
            [&](int j, double dx, double dy, double dz, double r2) {
                if (r2 < MIN_R2_EPSILON) return;

                // Maintain N3L conservation for active pairs, but ensure
                // inactive neighbors are always processed by the active
                // particle
                if (gas.is_active[j] && j <= static_cast<int>(i)) return;

                // Particles interact if they fall within either smoothing
                // length
                if (r2 < search_sq || r2 < gas.h[j] * gas.h[j]) {
                    Reconstruction::ParticleState p_j;
                    p_j.pos = Eigen::Vector3d(gas.pos_x[j], gas.pos_y[j],
                                              gas.pos_z[j]);
                    p_j.mass = gas.mass[j];
                    p_j.rho = gas.rho[j];
                    p_j.h = gas.h[j];
                    p_j.omega = gas.omega[j];
                    p_j.vel =
                        Eigen::Vector3d(gas.vel_x_pred[j], gas.vel_y_pred[j],
                                        gas.vel_z_pred[j]);
                    p_j.pressure = gas.pressure_pred[j];

                    Reconstruction::ParticleGradients grad_j;
                    grad_j.grad_rho = gas.grad_rho[j];
                    grad_j.grad_p = gas.grad_p[j];
                    grad_j.grad_vx = gas.grad_vx[j];
                    grad_j.grad_vy = gas.grad_vy[j];
                    grad_j.grad_vz = gas.grad_vz[j];
#ifdef USE_DUAL_METRIC_MFM
                    grad_j.ill_conditioned = false;

                    Reconstruction::ReconstructedFace face =
                        compute_face_reconstruction(
                            p_i, grad_i, p_j, grad_j, gas.B_face_matrix[i],
                            gas.B_face_matrix[j], Eigen::Vector3d(dx, dy, dz),
                            r2, config, pressure_floor);
#else
                    grad_j.ill_conditioned =
                        (gas.cond_num[j] < 0.0 ||
                         gas.cond_num[j] > max_condition_number);

                    Reconstruction::ReconstructedFace face =
                        compute_face_reconstruction(
                            p_i, grad_i, p_j, grad_j, gas.B_matrix[i],
                            gas.B_matrix[j], Eigen::Vector3d(dx, dy, dz), r2,
                            config, pressure_floor);
#endif

                    if (!face.is_valid) return;
                    if (face.used_sph_fallback) step_sph_fallbacks++;

                    // Enforce EOS
                    double p_eos_L = Thermodynamics::get_eos_pressure_code(
                        face.rho_L, a, config);
                    double p_eos_R = Thermodynamics::get_eos_pressure_code(
                        face.rho_R, a, config);
                    face.p_L = std::max(face.p_L, p_eos_L);
                    face.p_R = std::max(face.p_R, p_eos_R);

                    double fraction_i = p_i.h / (p_i.h + p_j.h);
                    Eigen::Vector3d v_frame =
                        p_i.vel + fraction_i * (p_j.vel - p_i.vel);

                    Riemann::FaceFlux flux_1d;
                    if (config.use_exact_riemann) {
                        flux_1d =
                            Riemann::solve_exact(face, v_frame, config.gamma);
                    } else {
                        flux_1d =
                            Riemann::solve_hllc(face, v_frame, config.gamma);
                    }

                    // Fallback to First-Order Reconstruction if solvers fail
                    if (!flux_1d.success) {
                        // Use particle center values
                        face.rho_L = p_i.rho;
                        face.rho_R = p_j.rho;
                        face.p_L = p_i.pressure;
                        face.p_R = p_j.pressure;
                        face.v_L = p_i.vel;
                        face.v_R = p_j.vel;

                        // Retry the exact solver with the flat states
                        flux_1d =
                            Riemann::solve_exact(face, v_frame, config.gamma);
                    }

                    // Final fallback: Zero-Flux State
                    if (!flux_1d.success) {
                        DebugUtils::print_riemann_diagnostic(
                            i, j, face, v_frame, config.gamma, flux_1d.error);
                        flux_1d.P_star = 0.0;
                        flux_1d.S_star = 0.0;
                        flux_1d.flux_mom = Eigen::Vector3d::Zero();
                        riemann_failed_cases++;
                    }

                    // Calculate Maximum Signal Velocity for the CFL
                    // condition
                    update_signal_velocities(p_i, p_j, dx, dy, dz, r2,
                                             config.gamma, gas.v_sig_max[i],
                                             gas.v_sig_max[j]);

                    double P_star_com = flux_1d.P_star;

                    Eigen::Vector3d Force_mom = P_star_com * face.area_vec;
                    Eigen::Vector3d v_star_lab =
                        v_frame + (flux_1d.S_star * face.n);

                    double work_i =
                        P_star_com * (v_star_lab - p_i.vel).dot(face.area_vec);
                    double du_dt_i = -work_i / p_i.mass;

                    double Rate_energy =
                        P_star_com * v_star_lab.dot(face.area_vec);
                    double de_dt_i = -Rate_energy / p_i.mass;

                    double work_j =
                        P_star_com * (v_star_lab - p_j.vel).dot(face.area_vec);
                    double du_dt_j = work_j / p_j.mass;
                    double de_dt_j = Rate_energy / p_j.mass;

                    // Determine the interaction timestep
                    const uint64_t ti_start_i =
                        (gas.ti_end[i] >= gas.ti_step[i])
                            ? (gas.ti_end[i] - gas.ti_step[i])
                            : 0ULL;
                    const uint64_t ti_start_j =
                        (gas.ti_end[j] >= gas.ti_step[j])
                            ? (gas.ti_end[j] - gas.ti_step[j])
                            : 0ULL;
                    const uint64_t ti_last_pair =
                        std::max(ti_start_i, ti_start_j);
                    const uint64_t ti_int =
                        (gas.ti_global_time > ti_last_pair)
                            ? (gas.ti_global_time - ti_last_pair)
                            : 0ULL;
                    const double dt_int =
                        static_cast<double>(ti_int) * config.timebase_to_float;

                    if (config.enable_metal_diffusion) {
                        const double D_i = gas.diff_coeff[i];
                        const double D_j = gas.diff_coeff[j];
                        const double dZ = gas.metal_frac[j] - gas.metal_frac[i];

                        if (D_i > 0.0 && D_j > 0.0 && dZ != 0.0) {
                            const double D_ij = (2.0 * D_i * D_j) / (D_i + D_j);
                            const double rho_ij = 0.5 * (p_i.rho + p_j.rho);
                            const double area_dot_r = std::max(
                                0.0,
                                face.area_vec.dot(Eigen::Vector3d(dx, dy, dz)));

                            double dM_Z =
                                D_ij * rho_ij * (area_dot_r / r2) * dZ * dt_int;

                            // Stability cap to prevent overshooting
                            const double max_dM_Z = 0.25 *
                                                    ((p_i.mass * p_j.mass) /
                                                     (p_i.mass + p_j.mass)) *
                                                    std::abs(dZ);
                            dM_Z =
                                std::max(-max_dM_Z, std::min(dM_Z, max_dM_Z));

#pragma omp atomic
                            gas.hydro_dM_Z[i] += dM_Z;
#pragma omp atomic
                            gas.hydro_dM_Z[j] -= dM_Z;
                        }
                    }

#pragma omp atomic
                    gas.hydro_dv_x[i] -= (Force_mom.x() / p_i.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_dv_y[i] -= (Force_mom.y() / p_i.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_dv_z[i] -= (Force_mom.z() / p_i.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_du[i] += du_dt_i * dt_int;
#pragma omp atomic
                    gas.hydro_de[i] += de_dt_i * dt_int;

                // Populate impulses for particle j (Active or Inactive)
#pragma omp atomic
                    gas.hydro_dv_x[j] += (Force_mom.x() / p_j.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_dv_y[j] += (Force_mom.y() / p_j.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_dv_z[j] += (Force_mom.z() / p_j.mass) * dt_int;
#pragma omp atomic
                    gas.hydro_du[j] += du_dt_j * dt_int;
#pragma omp atomic
                    gas.hydro_de[j] += de_dt_j * dt_int;

                // Apply the flux to the active particle 'i'
#pragma omp atomic
                    gas.hydro_acc_x[i] -= Force_mom.x() / p_i.mass;
#pragma omp atomic
                    gas.hydro_acc_y[i] -= Force_mom.y() / p_i.mass;
#pragma omp atomic
                    gas.hydro_acc_z[i] -= Force_mom.z() / p_i.mass;

                    // Apply the reverse flux to j if j is also active
                    if (gas.is_active[j]) {
#pragma omp atomic
                        gas.hydro_acc_x[j] += Force_mom.x() / p_j.mass;
#pragma omp atomic
                        gas.hydro_acc_y[j] += Force_mom.y() / p_j.mass;
#pragma omp atomic
                        gas.hydro_acc_z[j] += Force_mom.z() / p_j.mass;
                    }
                }
            });
    }
    gas.diag.sph_fallback += step_sph_fallbacks;
    gas.diag.riemann_failed += riemann_failed_cases;
}

void step(GasParticleSystem& gas, const Config& config, double a,
          uint64_t ti_dt) {
    double a_hydro = a;
    if (config.expanding_universe && ti_dt > 0 &&
        gas.ti_global_time >= ti_dt) {
        const double t_sub_mid = (static_cast<double>(gas.ti_global_time) -
                                  0.5 * static_cast<double>(ti_dt)) *
                                 config.timebase_to_float;
        a_hydro = Cosmology::get_scale_factor(t_sub_mid, config);
    }
    
    Thermodynamics::predict_primitive_variables(gas, config, a_hydro, ti_dt);
    compute_gradients(gas, config);
    compute_forces(gas, config, a_hydro);
}

double get_timestep(const GasParticleSystem& gas, const Config& config) {
    if (gas.num_particles == 0 || config.individual_particle_timesteps) {
        return std::numeric_limits<double>::infinity();
    }

    double min_dt = std::numeric_limits<double>::infinity();

#pragma omp parallel for reduction(min : min_dt) schedule(static)
    for (size_t i = 0; i < gas.num_particles; ++i) {
        // v_sig_max is cached during compute_hydro_forces
        const double c_s_i =
            (gas.rho[i] > 0.0 && gas.pressure[i] > 0.0)
                ? std::sqrt(config.gamma * gas.pressure[i] / gas.rho[i])
                : 0.0;
        const double v_sig = std::max(gas.v_sig_max[i], 2.0 * c_s_i);
        if (v_sig > MIN_SIGNAL_VELOCITY) {
            double dt_i = gas.h[i] / v_sig;
            if (dt_i < min_dt) {
                min_dt = dt_i;
            }
        }
    }

    // BOOTSTRAP: On the first step forces haven't been computed yet,
    // so v_sig_max is 0. Provide a small timestep to get the engine started
    if (min_dt == std::numeric_limits<double>::infinity()) {
        return config.fixed_dt / std::pow(2.0, 10.0);
    }

    return min_dt * config.hydro_courant_factor;
}

}  // namespace HydroSolver
