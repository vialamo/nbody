#include "stellar_feedback.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "kernels.h"
#include "lbvh.h"
#include "star.h"
#include "thermodynamics.h"

StellarFeedback::StellarFeedback(const Config& config) : rng(config.seed + 1) {}

size_t StellarFeedback::apply_feedback(StarParticleSystem& stars,
                                       GasParticleSystem& gas,
                                       const Config& config, double t,
                                       double a) {
    if ((!config.enable_sn_feedback && !config.enable_stellar_mass_return) ||
        stars.num_particles == 0 || gas.num_particles == 0) {
        return 0;
    }

    const double code_to_myr = config.unit_time_gyr * 1.0e3;
    const double t_sn_code =
        (config.sn_delay_myr * 1.0e-3) / config.unit_time_gyr;

    const double gamma_minus_1 = config.gamma - 1.0;
    const double delta_u_phys =
        (Constants::K_B_CGS * config.sn_delta_t_k) /
        (gamma_minus_1 * config.sn_mu_ionized * Constants::M_P_CGS);

    const double v_unit_sq =
        config.unit_velocity_cgs * config.unit_velocity_cgs;
    const double delta_u_code = delta_u_phys / (v_unit_sq * a * a);
    const double eps_sn_cgs =
        config.sn_energy_per_msun_erg / Constants::MSUN_CGS;
    const double u_floor = Thermodynamics::get_u_floor(a, config);

    const size_t target_ngb = std::min(
        static_cast<size_t>(config.target_neighbors), gas.num_particles);
    const double max_search_r =
        0.5 * std::min({config.domain_size.x, config.domain_size.y,
                        config.domain_size.z});
    const double init_search_r =
        std::max(config.base_comoving_softening * 2.0, 1.0e-4);

    struct GasNeighbor {
        int idx;
        double r2;
        double weight;
    };
    std::vector<GasNeighbor> neighbors;
    neighbors.reserve(target_ngb * 2);

    size_t total_heated = 0;
    double step_sn_energy = 0.0;
    double step_ke_returned = 0.0;

    // Serial loop keeps RNG deterministic and prevents race conditions when
    // neighboring stars deposit onto overlapping gas particles
    for (size_t s = 0; s < stars.num_particles; ++s) {
        const double age_code = t - stars.birth_time[s];
        if (age_code <= 0.0) continue;

        const bool was_exploded = (stars.has_exploded[s] != 0);
        const bool do_sn_burst = config.enable_sn_feedback && !was_exploded &&
                                 (age_code >= t_sn_code);

        // Evaluate cumulative Chabrier SSP mass loss (Leitner & Kravtsov 2011)
        double dm_eject = 0.0;
        bool do_mass_return = false;
        if (config.enable_stellar_mass_return) {
            const double age_myr = age_code * code_to_myr;
            if (age_myr > config.stellar_mass_return_t0_myr) {
                double f_loss =
                    config.stellar_mass_return_f0 *
                    std::log((age_myr - config.stellar_mass_return_t0_myr) /
                                 config.stellar_mass_return_lambda_myr +
                             1.0);
                f_loss = std::clamp(f_loss, 0.0,
                                    config.stellar_mass_return_max_frac);

                const double m_init = stars.initial_mass[s];
                const double m_target = m_init * (1.0 - f_loss);
                if (stars.mass[s] > m_target) {
                    const double candidate_dm = stars.mass[s] - m_target;
                    const bool cadence_met =
                        (candidate_dm >=
                         config.stellar_mass_return_min_step_frac * m_init);
                    if (do_sn_burst || (stars.is_active[s] && cadence_met)) {
                        dm_eject = candidate_dm;
                        do_mass_return = true;
                    }
                }
            }
        }

        if (!do_sn_burst && !do_mass_return) continue;

        const double sx = stars.pos_x[s];
        const double sy = stars.pos_y[s];
        const double sz = stars.pos_z[s];

        // Expanding-radius LBVH search to gather at least target_ngb neighbors
        double r_search = init_search_r;
        neighbors.clear();
        while (true) {
            neighbors.clear();
            const double search_sq = r_search * r_search;
            LBVH::traverse(gas.bvh_nodes.data(), gas.pos_x.data(),
                           gas.pos_y.data(), gas.pos_z.data(), sx, sy, sz,
                           search_sq, config.domain_size,
                           [&](int j, double /*dx*/, double /*dy*/,
                               double /*dz*/, double r2) {
                               if (r2 <= search_sq) {
                                   neighbors.push_back({j, r2, 0.0});
                               }
                           });

            if (neighbors.size() >= target_ngb || r_search >= max_search_r) {
                break;
            }
            r_search = std::min(r_search * 2.0, max_search_r);
        }

        if (neighbors.empty()) continue;

        // Keep only the target_ngb closest gas particles
        if (neighbors.size() > target_ngb) {
            std::nth_element(
                neighbors.begin(), neighbors.begin() + target_ngb,
                neighbors.end(),
                [](const GasNeighbor& lhs, const GasNeighbor& rhs) {
                    return lhs.r2 < rhs.r2;
                });
            neighbors.resize(target_ngb);
        }

        // Compute normalized cubic-spline kernel weights (1h support -> 1.05x
        // max radius ensures outermost gathered neighbor gets non-zero weight)
        double max_r2 = 0.0;
        for (const auto& nb : neighbors) {
            max_r2 = std::max(max_r2, nb.r2);
        }
        const double h_kern = std::max(1.05 * std::sqrt(max_r2), 1.0e-12);

        double sum_w = 0.0;
        for (auto& nb : neighbors) {
            double W = 0.0;
            Kernels::cubic_spline_value(std::sqrt(nb.r2), h_kern, W);
            nb.weight = W;
            sum_w += W;
        }
        if (sum_w > 0.0) {
            const double inv_sum_w = 1.0 / sum_w;
            for (auto& nb : neighbors) {
                nb.weight *= inv_sum_w;
            }
        } else {
            const double flat_w = 1.0 / static_cast<double>(neighbors.size());
            for (auto& nb : neighbors) {
                nb.weight = flat_w;
            }
        }

        // ====================================================================
        // Conserved Mass, Momentum, Kinetic-Thermalization & Metals
        // ====================================================================
        const double z_star = std::clamp(stars.metal_frac[s], 0.0, 1.0);
        double dm_z_total = 0.0;

        if (do_mass_return) {
            // Pre-existing stellar envelope metals returned with ejecta
            dm_z_total += z_star * dm_eject;

            // Newly synthesized post-SNII AGB / Type Ia metals
            if (was_exploded && config.agb_metal_yield > 0.0) {
                dm_z_total +=
                    config.agb_metal_yield * dm_eject * (1.0 - z_star);
            }
        }

        // Newly synthesized prompt SNII metals (fires once at sn_delay_myr)
        if (do_sn_burst && config.sn_metal_yield > 0.0) {
            dm_z_total +=
                config.sn_metal_yield * stars.initial_mass[s] * (1.0 - z_star);
        }

        // If mass is ejected without a simultaneous SN burst, cap ejecta Z <= 1
        if (do_mass_return && !do_sn_burst) {
            dm_z_total = std::min(dm_z_total, dm_eject);
        }

        if (do_mass_return) {
            const double svx = stars.vel_x[s];
            const double svy = stars.vel_y[s];
            const double svz = stars.vel_z[s];
            const double sv_sq = svx * svx + svy * svy + svz * svz;

            stars.mass[s] -= dm_eject;
            step_ke_returned += 0.5 * dm_eject * sv_sq;

            for (const auto& nb : neighbors) {
                const int j = nb.idx;
                const double dm_j = nb.weight * dm_eject;
                if (dm_j <= 0.0) continue;

                const double m_old = gas.mass[j];
                const double m_new = m_old + dm_j;
                const double inv_m_new = 1.0 / m_new;
                const double reduced_m = (m_old * dm_j) * inv_m_new;

                // Metallicity update (exact metal mass conservation)
                const double dm_z_j = nb.weight * dm_z_total;
                gas.metal_frac[j] = std::clamp(
                    (m_old * gas.metal_frac[j] + dm_z_j) * inv_m_new, 0.0, 1.0);

                // Scale density proportionally so V_j = m_j / rho_j stays
                //    invariant until the next DensitySolver pass
                const double rho_new = gas.rho[j] * (m_new / m_old);
                gas.rho[j] = rho_new;
                gas.mass[j] = m_new;

                const double p_eos =
                    Thermodynamics::get_eos_pressure_code(rho_new, a, config);

                // Active / current state momentum & shock-thermalization
                {
                    const double dvx = svx - gas.vel_x[j];
                    const double dvy = svy - gas.vel_y[j];
                    const double dvz = svz - gas.vel_z[j];
                    const double e_rel_therm =
                        0.5 * reduced_m * (dvx * dvx + dvy * dvy + dvz * dvz);

                    const double vx_new =
                        (m_old * gas.vel_x[j] + dm_j * svx) * inv_m_new;
                    const double vy_new =
                        (m_old * gas.vel_y[j] + dm_j * svy) * inv_m_new;
                    const double vz_new =
                        (m_old * gas.vel_z[j] + dm_j * svz) * inv_m_new;

                    double u_new = (m_old * gas.u[j] + e_rel_therm) * inv_m_new;
                    if (u_new < u_floor) {
                        gas.budget.floor_injection += (u_floor - u_new) * m_new;
                        u_new = u_floor;
                    }

                    gas.vel_x[j] = vx_new;
                    gas.vel_y[j] = vy_new;
                    gas.vel_z[j] = vz_new;
                    gas.u[j] = u_new;
                    gas.total_energy[j] =
                        u_new + 0.5 * (vx_new * vx_new + vy_new * vy_new +
                                       vz_new * vz_new);

                    gas.entropy[j] = gamma_minus_1 * u_new /
                                     std::pow(rho_new, gamma_minus_1);
                    gas.pressure[j] =
                        std::max(gamma_minus_1 * rho_new * u_new, p_eos);

                    const double c_s_new =
                        std::sqrt(config.gamma * gas.pressure[j] / rho_new);
                    gas.v_sig_max[j] =
                        std::max(gas.v_sig_max[j], 2.0 * c_s_new);
                }

                // Sleeping particle snapshot sync & wake-up flag
                if (config.individual_particle_timesteps && !gas.is_active[j]) {
                    const double s_dvx = svx - gas.snap_vel_x[j];
                    const double s_dvy = svy - gas.snap_vel_y[j];
                    const double s_dvz = svz - gas.snap_vel_z[j];
                    const double s_e_rel =
                        0.5 * reduced_m *
                        (s_dvx * s_dvx + s_dvy * s_dvy + s_dvz * s_dvz);

                    const double svx_new =
                        (m_old * gas.snap_vel_x[j] + dm_j * svx) * inv_m_new;
                    const double svy_new =
                        (m_old * gas.snap_vel_y[j] + dm_j * svy) * inv_m_new;
                    const double svz_new =
                        (m_old * gas.snap_vel_z[j] + dm_j * svz) * inv_m_new;

                    const double su_new = std::max(
                        (m_old * gas.snap_u[j] + s_e_rel) * inv_m_new, u_floor);

                    gas.snap_vel_x[j] = svx_new;
                    gas.snap_vel_y[j] = svy_new;
                    gas.snap_vel_z[j] = svz_new;
                    gas.snap_u[j] = su_new;
                    gas.snap_total_energy[j] =
                        su_new + 0.5 * (svx_new * svx_new + svy_new * svy_new +
                                        svz_new * svz_new);
                    gas.snap_entropy[j] = gamma_minus_1 * su_new /
                                          std::pow(rho_new, gamma_minus_1);
                    gas.snap_pressure[j] =
                        std::max(gamma_minus_1 * rho_new * su_new, p_eos);
                    gas.needs_wakeup[j] = 1;
                }
            }
        } else if (dm_z_total > 0.0) {
            // Pure SNII metal enrichment when enable_stellar_mass_return ==
            // false
            for (const auto& nb : neighbors) {
                const int j = nb.idx;
                const double dm_z_j = nb.weight * dm_z_total;
                gas.metal_frac[j] = std::clamp(
                    gas.metal_frac[j] + dm_z_j / gas.mass[j], 0.0, 1.0);
            }
        }

        // ====================================================================
        // Stochastic Thermal SNII Feedback (Dalla Vecchia & Schaye 2012)
        // ====================================================================
        if (do_sn_burst) {
            stars.has_exploded[s] = 1;

            double m_ngb_code = 0.0;
            for (const auto& nb : neighbors) {
                m_ngb_code += gas.mass[nb.idx];
            }
            if (m_ngb_code <= 0.0) continue;

            double p = (config.sn_f_th * eps_sn_cgs * stars.initial_mass[s]) /
                       (delta_u_phys * m_ngb_code);

            double actual_delta_u = delta_u_code;
            if (p > 1.0) {
                actual_delta_u *= p;
                p = 1.0;
            }

            for (const auto& nb : neighbors) {
                if (p >= 1.0 || uniform_dist(rng) < p) {
                    const int j = nb.idx;

                    gas.u[j] += actual_delta_u;
                    gas.total_energy[j] += actual_delta_u;

                    gas.entropy[j] = gamma_minus_1 * gas.u[j] /
                                     std::pow(gas.rho[j], gamma_minus_1);
                    const double p_eos = Thermodynamics::get_eos_pressure_code(
                        gas.rho[j], a, config);
                    gas.pressure[j] =
                        std::max(gamma_minus_1 * gas.rho[j] * gas.u[j], p_eos);

                    const double c_s_new =
                        std::sqrt(config.gamma * gas.pressure[j] / gas.rho[j]);
                    gas.v_sig_max[j] =
                        std::max(gas.v_sig_max[j], 2.0 * c_s_new);

                    if (config.individual_particle_timesteps &&
                        !gas.is_active[j]) {
                        gas.snap_u[j] += actual_delta_u;
                        gas.snap_total_energy[j] += actual_delta_u;
                        gas.snap_entropy[j] =
                            gamma_minus_1 * gas.snap_u[j] /
                            std::pow(gas.rho[j], gamma_minus_1);
                        gas.snap_pressure[j] = std::max(
                            gamma_minus_1 * gas.rho[j] * gas.snap_u[j], p_eos);
                        gas.needs_wakeup[j] = 1;
                    }

                    step_sn_energy += gas.mass[j] * actual_delta_u;
                    total_heated++;
                }
            }
        }
    }

    if (step_ke_returned > 0.0) {
        stars.budget.sf_ke_transfer -= step_ke_returned;
        gas.budget.sf_ke_transfer += step_ke_returned;
    }
    gas.budget.sn_feedback_energy += step_sn_energy;

    return total_heated;
}
