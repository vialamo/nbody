#include "stellar_feedback.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "integrator.h"
#include "kernels.h"
#include "lbvh.h"
#include "math_utils.h"
#include "star.h"
#include "thermodynamics.h"

namespace {

struct GasNeighbor {
    int idx;
    double r2;
    double weight;
};

}  // namespace

StellarFeedback::StellarFeedback(const Config& /*config*/) {}

size_t StellarFeedback::apply_feedback(StarParticleSystem& stars,
                                       GasParticleSystem& gas,
                                       const Config& config, double t,
                                       double a) {
    if ((!config.enable_sn_feedback && !config.enable_stellar_mass_return) ||
        stars.num_particles == 0 || gas.num_particles == 0) {
        return 0;
    }

    const double a2 = a * a;
    const double inv_a2 = 1.0 / a2;
    const double gamma_minus_1 = config.gamma - 1.0;

    size_t total_heated = 0;
    double step_sn_energy = 0.0;

    // Flush staged SNII thermal energy onto particles that just woke up
    const size_t num_active_gas = gas.get_num_active();
    if (config.individual_particle_timesteps && config.enable_sn_feedback &&
        num_active_gas > 0) {
#pragma omp parallel for schedule(static) \
    reduction(+ : total_heated, step_sn_energy) if (num_active_gas >= 256)
        for (size_t k = 0; k < num_active_gas; ++k) {
            const size_t i = static_cast<size_t>(gas.active_indices[k]);
            const double staged_e_a2 = gas.pending_sn_energy[i];
            if (staged_e_a2 <= 0.0) continue;

            gas.pending_sn_energy[i] = 0.0;

            const double m_i = gas.mass[i];
            if (m_i <= 0.0) continue;

            const double dE_sn = staged_e_a2 * inv_a2;
            const double du_sn = dE_sn / m_i;
            const double rho_i = gas.rho[i];

            gas.u[i] += du_sn;
            gas.total_energy[i] += du_sn;
            gas.entropy[i] =
                gamma_minus_1 * gas.u[i] / std::pow(rho_i, gamma_minus_1);
            gas.pressure[i] = gamma_minus_1 * rho_i * gas.u[i];

            const double c_s_new =
                std::sqrt(config.gamma * gas.pressure[i] / rho_i);
            gas.v_sig_max[i] = std::max(gas.v_sig_max[i], 2.0 * c_s_new);
            gas.changed_timestep[i] = 1;

            step_sn_energy += dE_sn;
            total_heated++;
        }
    }

    const double code_to_myr = config.unit_time_gyr * 1.0e3;
    const double t_sn_code =
        (config.sn_delay_myr * 1.0e-3) / config.unit_time_gyr;

    const double delta_u_phys =
        (Constants::K_B_CGS * config.sn_delta_t_k) /
        (gamma_minus_1 * config.sn_mu_ionized * Constants::M_P_CGS);

    const double v_unit_sq =
        config.unit_velocity_cgs * config.unit_velocity_cgs;
    const double delta_u_code = delta_u_phys / (v_unit_sq * a * a);
    const double eps_sn_cgs =
        config.sn_energy_per_msun_erg / Constants::MSUN_CGS;
    const double u_floor = Thermodynamics::get_u_floor(a, config);

    auto compute_mass_loss_frac = [&](double age_myr) -> double {
        if (age_myr <= config.stellar_mass_return_t0_myr) return 0.0;
        const double f_raw =
            config.stellar_mass_return_f0 *
            std::log((age_myr - config.stellar_mass_return_t0_myr) /
                         config.stellar_mass_return_lambda_myr +
                     1.0);
        return std::clamp(f_raw, 0.0, config.stellar_mass_return_max_frac);
    };

    const double f_loss_sn = config.enable_stellar_mass_return
                                 ? compute_mass_loss_frac(config.sn_delay_myr)
                                 : 0.0;
    const double sn_ejecta_yield =
        (config.enable_stellar_mass_return && config.enable_sn_feedback &&
         config.sn_metal_yield > 0.0 && f_loss_sn > 0.0)
            ? std::min(1.0, config.sn_metal_yield / f_loss_sn)
            : 0.0;
    const double prompt_sn_residual_yield =
        (!config.enable_stellar_mass_return)
            ? config.sn_metal_yield
            : ((config.enable_sn_feedback && config.sn_metal_yield > f_loss_sn)
                   ? (config.sn_metal_yield - f_loss_sn)
                   : 0.0);

    const size_t target_ngb = std::min(
        static_cast<size_t>(config.target_neighbors), gas.num_particles);
    const double max_search_r =
        0.5 * std::min({config.domain_size.x, config.domain_size.y,
                        config.domain_size.z});
    const double init_search_r =
        std::max(config.base_comoving_softening * 2.0, 1.0e-4);

    // ========================================================================
    // Filter eligible stars
    // ========================================================================
    ws.active_stars.clear();
    const int64_t num_stars = static_cast<int64_t>(stars.num_particles);

#pragma omp parallel if (num_stars >= 4096)
    {
        std::vector<ActiveStar> local_active;

#pragma omp for schedule(static) nowait
        for (int64_t s_idx = 0; s_idx < num_stars; ++s_idx) {
            const size_t s = static_cast<size_t>(s_idx);
            if (config.individual_particle_timesteps && !stars.is_active[s]) {
                continue;
            }

            const double age_code = t - stars.birth_time[s];
            if (age_code <= 0.0) continue;

            const bool was_exploded = (stars.has_exploded[s] != 0);
            const bool do_sn_burst = config.enable_sn_feedback &&
                                     !was_exploded && (age_code >= t_sn_code);

            // Evaluate cumulative Chabrier SSP mass loss (Leitner & Kravtsov
            // 2011), partitioned at the SNII/AGB turnoff boundary
            double dm_eject = 0.0;
            double dm_massive = 0.0;
            double dm_agb = 0.0;
            bool do_mass_return = false;
            if (config.enable_stellar_mass_return) {
                const double age_myr = age_code * code_to_myr;
                const double f_loss = compute_mass_loss_frac(age_myr);
                if (f_loss > 0.0) {
                    const double m_init = stars.initial_mass[s];
                    const double m_prev = stars.mass[s];
                    const double m_target = m_init * (1.0 - f_loss);
                    if (m_prev > m_target) {
                        const double candidate_dm = m_prev - m_target;
                        const bool cadence_met =
                            (candidate_dm >=
                             config.stellar_mass_return_min_step_frac * m_init);
                        if (do_sn_burst || cadence_met) {
                            dm_eject = candidate_dm;
                            const double m_sn_boundary =
                                m_init * (1.0 - f_loss_sn);
                            dm_massive = std::max(
                                0.0,
                                m_prev - std::max(m_target, m_sn_boundary));
                            dm_agb = dm_eject - dm_massive;
                            do_mass_return = true;
                        }
                    }
                }
            }

            if (!do_sn_burst && !do_mass_return) continue;

            local_active.push_back(
                {s, dm_eject, dm_massive, dm_agb,
                 static_cast<uint8_t>(do_mass_return ? 1 : 0),
                 static_cast<uint8_t>(do_sn_burst ? 1 : 0)});
        }

        if (!local_active.empty()) {
#pragma omp critical
            {
                ws.active_stars.insert(ws.active_stars.end(),
                                       local_active.begin(),
                                       local_active.end());
            }
        }
    }

    if (ws.active_stars.empty()) {
        gas.budget.sn_feedback_energy += step_sn_energy;
        return total_heated;
    }

    const uint64_t seed_u64 = static_cast<uint64_t>(config.seed);
    const int64_t num_active = static_cast<int64_t>(ws.active_stars.size());
    ws.prepare(gas.num_particles, ws.active_stars.size() * target_ngb);
    const uint64_t* gas_ids = gas.id.data();

    double step_ke_returned = 0.0;

// ========================================================================
// Parallel LBVH gather & atomic accumulation of conserved deltas
// ========================================================================
#pragma omp parallel reduction(+ : step_ke_returned) if (num_active > 1)
    {
        std::vector<GasNeighbor> neighbors;
        neighbors.reserve(target_ngb * 2);

        std::vector<int> local_touched;
        local_touched.reserve(256);

#pragma omp for schedule(dynamic, 16) nowait
        for (int64_t a_idx = 0; a_idx < num_active; ++a_idx) {
            const ActiveStar& item =
                ws.active_stars[static_cast<size_t>(a_idx)];
            const size_t s = item.idx;
            const bool do_mass_return = (item.do_mass_return != 0);
            const bool do_sn_burst = (item.do_sn_burst != 0);
            const double dm_eject = item.dm_eject;

            const double sx = stars.pos_x[s];
            const double sy = stars.pos_y[s];
            const double sz = stars.pos_z[s];

            // Expanding-radius LBVH search to gather at least target_ngb
            // neighbors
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

                if (neighbors.size() >= target_ngb ||
                    r_search >= max_search_r) {
                    break;
                }
                r_search = std::min(r_search * 2.0, max_search_r);
            }

            if (neighbors.empty()) continue;

            auto cmp_nb = [gas_ids](const GasNeighbor& lhs,
                                    const GasNeighbor& rhs) {
                if (lhs.r2 != rhs.r2) return lhs.r2 < rhs.r2;
                return gas_ids[lhs.idx] < gas_ids[rhs.idx];
            };

            if (neighbors.size() > target_ngb) {
                std::nth_element(neighbors.begin(),
                                 neighbors.begin() + target_ngb,
                                 neighbors.end(), cmp_nb);
                neighbors.resize(target_ngb);
            }
            std::sort(neighbors.begin(), neighbors.end(), cmp_nb);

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
                const double flat_w =
                    1.0 / static_cast<double>(neighbors.size());
                for (auto& nb : neighbors) {
                    nb.weight = flat_w;
                }
            }

            // Metal budget (recycled envelope + SNII massive-star ejecta +
            // delayed AGB/SNIa ejecta)
            const double z_star = std::clamp(stars.metal_frac[s], 0.0, 1.0);
            double dm_z_total = 0.0;

            if (do_mass_return) {
                dm_z_total += z_star * dm_eject;

                if (sn_ejecta_yield > 0.0 && item.dm_massive > 0.0) {
                    dm_z_total +=
                        sn_ejecta_yield * item.dm_massive * (1.0 - z_star);
                }

                if (config.agb_metal_yield > 0.0 && item.dm_agb > 0.0) {
                    dm_z_total +=
                        config.agb_metal_yield * item.dm_agb * (1.0 - z_star);
                }

                dm_z_total = std::min(dm_z_total, dm_eject);
            }

            if (do_sn_burst && prompt_sn_residual_yield > 0.0) {
                dm_z_total += prompt_sn_residual_yield * stars.initial_mass[s] *
                              (1.0 - z_star);
            }

            // Stage relative-frame mass, momentum, KE, and metal deltas
            if (do_mass_return) {
                const double svx = stars.vel_x[s];
                const double svy = stars.vel_y[s];
                const double svz = stars.vel_z[s];
                const double sv_sq = svx * svx + svy * svy + svz * svz;

                stars.mass[s] -= dm_eject;
                step_ke_returned += 0.5 * dm_eject * sv_sq;

                for (const auto& nb : neighbors) {
                    const int j = nb.idx;
                    const size_t ju = static_cast<size_t>(j);
                    const double dm_j = nb.weight * dm_eject;
                    const double dm_z_j = nb.weight * dm_z_total;
                    if (dm_j <= 0.0 && dm_z_j <= 0.0) continue;

                    if (dm_j > 0.0) {
                        const double dvx = svx - gas.vel_x[j];
                        const double dvy = svy - gas.vel_y[j];
                        const double dvz = svz - gas.vel_z[j];
                        const double dpx = dm_j * dvx;
                        const double dpy = dm_j * dvy;
                        const double dpz = dm_j * dvz;
                        const double dk =
                            0.5 * dm_j * (dvx * dvx + dvy * dvy + dvz * dvz);

#pragma omp atomic
                        ws.deltas[ju].dm += dm_j;
#pragma omp atomic
                        ws.deltas[ju].dp_x += dpx;
#pragma omp atomic
                        ws.deltas[ju].dp_y += dpy;
#pragma omp atomic
                        ws.deltas[ju].dp_z += dpz;
#pragma omp atomic
                        ws.deltas[ju].dk_rel += dk;
                    }

                    if (dm_z_j > 0.0) {
#pragma omp atomic
                        ws.deltas[ju].dm_z += dm_z_j;
                    }

                    if (ws.touched[ju].v.exchange(
                            1, std::memory_order_relaxed) == 0) {
                        local_touched.push_back(j);
                    }
                }
            } else if (dm_z_total > 0.0) {
                for (const auto& nb : neighbors) {
                    const int j = nb.idx;
                    const size_t ju = static_cast<size_t>(j);
                    const double dm_z_j = nb.weight * dm_z_total;
                    if (dm_z_j <= 0.0) continue;

#pragma omp atomic
                    ws.deltas[ju].dm_z += dm_z_j;

                    if (ws.touched[ju].v.exchange(
                            1, std::memory_order_relaxed) == 0) {
                        local_touched.push_back(j);
                    }
                }
            }

            // Stage stochastic SNII conserved thermal energy deltas
            if (do_sn_burst) {
                stars.has_exploded[s] = 1;

                double m_ngb_code = 0.0;
                for (const auto& nb : neighbors) {
                    m_ngb_code += gas.mass[nb.idx] +
                                  (do_mass_return ? nb.weight * dm_eject : 0.0);
                }

                if (m_ngb_code > 0.0) {
                    double p =
                        (config.sn_f_th * eps_sn_cgs * stars.initial_mass[s]) /
                        (delta_u_phys * m_ngb_code);

                    double actual_delta_u = delta_u_code;
                    if (p > 1.0) {
                        actual_delta_u *= p;
                        p = 1.0;
                    }

                    const uint64_t star_id = stars.id[s];

                    for (const auto& nb : neighbors) {
                        const int j = nb.idx;
                        const size_t ju = static_cast<size_t>(j);
                        const double u_rand = RandomUtils::uniform01_from_hash(
                            seed_u64, RandomUtils::SupernovaHeatDraw, star_id,
                            gas_ids[ju]);

                        if (p >= 1.0 || u_rand < p) {
                            const double m_j_post =
                                gas.mass[j] +
                                (do_mass_return ? nb.weight * dm_eject : 0.0);
                            const double dE_sn = m_j_post * actual_delta_u;

                            if (dE_sn > 0.0) {
#pragma omp atomic
                                ws.deltas[ju].dE_sn += dE_sn;

                                if (ws.touched[ju].v.exchange(
                                        1, std::memory_order_relaxed) == 0) {
                                    local_touched.push_back(j);
                                }
                            }
                        }
                    }
                }
            }
        }

        if (!local_touched.empty()) {
#pragma omp critical
            {
                ws.touched_indices.insert(ws.touched_indices.end(),
                                          local_touched.begin(),
                                          local_touched.end());
            }
        }
    }

    // ========================================================================
    // Parallel state update over unique touched gas particles
    // ========================================================================
    double step_floor_injection = 0.0;
    double step_k1_grav_delta = 0.0;
    double step_k1_exp_delta = 0.0;
    double step_k1_def_delta = 0.0;
    double step_k1_ent_delta = 0.0;
    double step_k1_floor_delta = 0.0;
    const int64_t num_touched = static_cast<int64_t>(ws.touched_indices.size());

#pragma omp parallel for schedule(static) reduction(                  \
        + : total_heated, step_sn_energy, step_floor_injection,       \
            step_k1_grav_delta, step_k1_exp_delta, step_k1_def_delta, \
            step_k1_ent_delta, step_k1_floor_delta) if (num_touched >= 64)
    for (int64_t idx = 0; idx < num_touched; ++idx) {
        const int j = ws.touched_indices[static_cast<size_t>(idx)];
        const size_t ju = static_cast<size_t>(j);
        const GasDelta d = ws.deltas[ju];

        // Clear workspace slot immediately while cache line is hot
        ws.deltas[ju] = GasDelta{};
        ws.touched[ju].v.store(0, std::memory_order_relaxed);

        const double m_old = gas.mass[j];
        const double m_new = m_old + d.dm;
        if (m_new <= 0.0) continue;
        const double inv_m_new = 1.0 / m_new;

        if (d.dm > 0.0 || d.dm_z > 0.0) {
            gas.metal_frac[j] = std::clamp(
                (m_old * gas.metal_frac[j] + d.dm_z) * inv_m_new, 0.0, 1.0);
        }

        if (d.dm <= 0.0 && d.dE_sn <= 0.0) {
            continue;
        }

        const bool is_sleeping =
            config.individual_particle_timesteps && !gas.is_active[j];

        // Pure SN heating on a sleeping neighbor: leave cold step & snapshot
        // untouched, stage conserved energy, and preview hot CFL sound speed
        if (is_sleeping && d.dm <= 0.0) {
            gas.pending_sn_energy[j] += d.dE_sn * a2;
            const double rho_j = gas.rho[j];
            const double u_preview =
                gas.u[j] + (gas.pending_sn_energy[j] * inv_a2) * inv_m_new;
            const double p_preview = gamma_minus_1 * rho_j * u_preview;
            const double c_s_preview =
                std::sqrt(config.gamma * p_preview / rho_j);
            gas.v_sig_max[j] = std::max(gas.v_sig_max[j], 2.0 * c_s_preview);
            gas.needs_wakeup[j] = 1;
            continue;
        }

        const double v0x = gas.vel_x[j];
        const double v0y = gas.vel_y[j];
        const double v0z = gas.vel_z[j];

        KickWork old_k1{};
        if (is_sleeping) {
            old_k1 =
                Integrator::compute_kick1_work_from_snap(gas, ju, a, config);
        }

        double rho_new = gas.rho[j];
        if (d.dm > 0.0) {
            const double mass_ratio = m_old * inv_m_new;
            rho_new *= (m_new / m_old);
            gas.rho[j] = rho_new;
            gas.mass[j] = m_new;
            gas.hydro_acc_x[j] *= mass_ratio;
            gas.hydro_acc_y[j] *= mass_ratio;
            gas.hydro_acc_z[j] *= mass_ratio;
        }

        const double inv_rho_gm1 = 1.0 / std::pow(rho_new, gamma_minus_1);
        const double u_eff_floor = std::max(
            u_floor, Thermodynamics::get_eos_u_code(rho_new, a, config));
        const double du_sn_immediate =
            is_sleeping ? 0.0 : (d.dE_sn * inv_m_new);

        if (d.dm > 0.0) {
            const double dp_sq =
                d.dp_x * d.dp_x + d.dp_y * d.dp_y + d.dp_z * d.dp_z;
            const double e_rel_therm =
                std::max(0.0, d.dk_rel - 0.5 * dp_sq * inv_m_new);

            const double vx_new = v0x + d.dp_x * inv_m_new;
            const double vy_new = v0y + d.dp_y * inv_m_new;
            const double vz_new = v0z + d.dp_z * inv_m_new;

            double u_new = (m_old * gas.u[j] + e_rel_therm) * inv_m_new;
            if (u_new < u_eff_floor) {
                if (!is_sleeping) {
                    step_floor_injection += (u_eff_floor - u_new) * m_new;
                }
                u_new = u_eff_floor;
            }
            u_new += du_sn_immediate;

            gas.vel_x[j] = vx_new;
            gas.vel_y[j] = vy_new;
            gas.vel_z[j] = vz_new;
            gas.u[j] = u_new;
            gas.total_energy[j] =
                u_new +
                0.5 * (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new);
        } else {
            gas.u[j] += du_sn_immediate;
            gas.total_energy[j] += du_sn_immediate;
        }

        const double u_curr = gas.u[j];
        gas.entropy[j] = gamma_minus_1 * u_curr * inv_rho_gm1;
        gas.pressure[j] = gamma_minus_1 * rho_new * u_curr;

        if (!is_sleeping && d.dE_sn > 0.0) {
            step_sn_energy += d.dE_sn;
            total_heated++;
            gas.changed_timestep[j] = 1;
        }

        // Sleeping particle snapshot sync (mass return) & SN staging
        if (is_sleeping) {
            if (d.dm > 0.0) {
                const double mass_ratio = m_old * inv_m_new;
                gas.hydro_dv_x[j] *= mass_ratio;
                gas.hydro_dv_y[j] *= mass_ratio;
                gas.hydro_dv_z[j] *= mass_ratio;
                gas.hydro_du[j] *= mass_ratio;
                gas.hydro_de[j] *= mass_ratio;
                gas.hydro_kick1_dv_x[j] *= mass_ratio;
                gas.hydro_kick1_dv_y[j] *= mass_ratio;
                gas.hydro_kick1_dv_z[j] *= mass_ratio;

                const double wx = v0x - gas.snap_vel_x[j];
                const double wy = v0y - gas.snap_vel_y[j];
                const double wz = v0z - gas.snap_vel_z[j];

                const double sdp_x = d.dp_x + d.dm * wx;
                const double sdp_y = d.dp_y + d.dm * wy;
                const double sdp_z = d.dp_z + d.dm * wz;
                const double sdp_sq =
                    sdp_x * sdp_x + sdp_y * sdp_y + sdp_z * sdp_z;

                const double sdk_rel =
                    d.dk_rel + (d.dp_x * wx + d.dp_y * wy + d.dp_z * wz) +
                    0.5 * d.dm * (wx * wx + wy * wy + wz * wz);
                const double s_e_rel =
                    std::max(0.0, sdk_rel - 0.5 * sdp_sq * inv_m_new);

                const double svx_new = gas.snap_vel_x[j] + sdp_x * inv_m_new;
                const double svy_new = gas.snap_vel_y[j] + sdp_y * inv_m_new;
                const double svz_new = gas.snap_vel_z[j] + sdp_z * inv_m_new;

                double su_new = (m_old * gas.snap_u[j] + s_e_rel) * inv_m_new;
                if (su_new < u_eff_floor) {
                    step_floor_injection += (u_eff_floor - su_new) * m_new;
                    su_new = u_eff_floor;
                }

                gas.snap_vel_x[j] = svx_new;
                gas.snap_vel_y[j] = svy_new;
                gas.snap_vel_z[j] = svz_new;
                gas.snap_u[j] = su_new;
                gas.snap_total_energy[j] =
                    su_new + 0.5 * (svx_new * svx_new + svy_new * svy_new +
                                    svz_new * svz_new);

                const KickWork new_k1 =
                    Integrator::compute_kick1_work_from_snap(gas, ju, a,
                                                             config);
                step_k1_grav_delta += (new_k1.grav_work - old_k1.grav_work);
                step_k1_exp_delta += (new_k1.exp_work - old_k1.exp_work);
                step_k1_def_delta += (new_k1.def_energy - old_k1.def_energy);
                step_k1_ent_delta +=
                    (new_k1.entropy_energy - old_k1.entropy_energy);
                step_k1_floor_delta +=
                    (new_k1.injected_energy - old_k1.injected_energy);
            }

            if (d.dE_sn > 0.0) {
                gas.pending_sn_energy[j] += d.dE_sn * a2;
            }
            gas.needs_wakeup[j] = 1;
        }

        const double u_preview =
            u_curr + (is_sleeping
                          ? (gas.pending_sn_energy[j] * inv_a2) * inv_m_new
                          : 0.0);
        const double p_preview = gamma_minus_1 * rho_new * u_preview;
        const double c_s_preview =
            std::sqrt(config.gamma * p_preview / rho_new);
        gas.v_sig_max[j] = std::max(gas.v_sig_max[j], 2.0 * c_s_preview);
    }

    if (step_ke_returned > 0.0) {
        stars.budget.sf_ke_transfer -= step_ke_returned;
        gas.budget.sf_ke_transfer += step_ke_returned;
    }
    gas.budget.sn_feedback_energy += step_sn_energy;
    gas.budget.gravitational_work += step_k1_grav_delta;
    gas.budget.expansion_work += step_k1_exp_delta;
    gas.budget.def_switch += step_k1_def_delta;
    gas.budget.entropy_switch += step_k1_ent_delta;
    gas.budget.floor_injection += step_floor_injection + step_k1_floor_delta;

    return total_heated;
}
