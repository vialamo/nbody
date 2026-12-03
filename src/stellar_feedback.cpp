#include "stellar_feedback.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "lbvh.h"
#include "star.h"
#include "thermodynamics.h"

StellarFeedback::StellarFeedback(const Config& config) : rng(config.seed + 1) {}

size_t StellarFeedback::apply_sn_feedback(StarParticleSystem& stars,
                                          GasParticleSystem& gas,
                                          const Config& config, double t,
                                          double a) {
    if (!config.enable_sn_feedback || stars.num_particles == 0 ||
        gas.num_particles == 0) {
        return 0;
    }

    // Delay time in code units (sn_delay_myr -> Gyr -> code time)
    const double t_sn_code =
        (config.sn_delay_myr * 1.0e-3) / config.unit_time_gyr;

    // Physical specific internal energy jump [erg / g] for Delta T
    const double gamma_minus_1 = config.gamma - 1.0;
    const double delta_u_phys =
        (Constants::K_B_CGS * config.sn_delta_t_k) /
        (gamma_minus_1 * config.sn_mu_ionized * Constants::M_P_CGS);

    // Convert Delta u to comoving code units
    const double v_unit_sq =
        config.unit_velocity_cgs * config.unit_velocity_cgs;
    const double delta_u_code = delta_u_phys / (v_unit_sq * a * a);

    // Available SN energy per gram of initial stellar mass [erg / g]
    const double eps_sn_cgs =
        config.sn_energy_per_msun_erg / Constants::MSUN_CGS;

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
    };
    std::vector<GasNeighbor> neighbors;
    neighbors.reserve(target_ngb * 2);

    size_t total_heated = 0;
    double step_sn_energy = 0.0;

    // Serial loop keeps RNG 100% deterministic and avoids race conditions on
    // gas.u[j] when two nearby stars explode on the same step
    for (size_t s = 0; s < stars.num_particles; ++s) {
        if (stars.has_exploded[s]) continue;
        if ((t - stars.birth_time[s]) < t_sn_code) continue;

        stars.has_exploded[s] = 1;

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
                                   neighbors.push_back({j, r2});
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

        // Sum neighbor gas mass (code units; mass unit cancels in probability)
        double m_ngb_code = 0.0;
        for (const auto& nb : neighbors) {
            m_ngb_code += gas.mass[nb.idx];
        }
        if (m_ngb_code <= 0.0) continue;

        // Smoothly enrich all neighboring gas particles (conserves metal mass)
        // (Springel & Hernquist 2003)
        if (config.sn_metal_yield > 0.0) {
            const double delta_z =
                (config.sn_metal_yield * stars.initial_mass[s]) / m_ngb_code;
            for (const auto& nb : neighbors) {
                const int j = nb.idx;
                gas.metal_frac[j] = std::min(1.0, gas.metal_frac[j] + delta_z);
            }
        }

        // Heating probability p = E_SN / (delta_u_phys * M_ngb)
        double p = (config.sn_f_th * eps_sn_cgs * stars.initial_mass[s]) /
                   (delta_u_phys * m_ngb_code);

        // If p > 1, heat all neighbors and scale delta_u so no energy is lost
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

                // Re-sync entropy and pressure to the heated state
                gas.entropy[j] = gamma_minus_1 * gas.u[j] /
                                 std::pow(gas.rho[j], gamma_minus_1);
                gas.pressure[j] = gamma_minus_1 * gas.rho[j] * gas.u[j];
                const double p_eos = Thermodynamics::get_eos_pressure_code(
                    gas.rho[j], a, config);
                gas.pressure[j] = std::max(gas.pressure[j], p_eos);

                const double c_s_new =
                    std::sqrt(config.gamma * gas.pressure[j] / gas.rho[j]);
                gas.v_sig_max[j] = std::max(gas.v_sig_max[j], 2.0 * c_s_new);

                if (config.individual_particle_timesteps && !gas.is_active[j]) {
                    gas.snap_u[j] += actual_delta_u;
                    gas.snap_total_energy[j] += actual_delta_u;
                    gas.snap_entropy[j] = gamma_minus_1 * gas.snap_u[j] /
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

    gas.budget.sn_feedback_energy += step_sn_energy;
    return total_heated;
}
