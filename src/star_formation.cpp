#include "star_formation.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "math_utils.h"
#include "star.h"
#include "thermodynamics.h"

// Stinson et al. (2006)
// Star Formation and Feedback in SPH Simulations
// arXiv:astro-ph/0602350

StarFormation::StarFormation(const Config& /*config*/) {}

size_t StarFormation::apply_star_formation(GasParticleSystem& gas,
                                           StarParticleSystem& stars,
                                           const Config& config, double t,
                                           double a, double H,
                                           double mean_gas_density_code) {
    if (!config.enable_star_formation) return 0;

    const size_t num_active = gas.get_num_active();
    if (num_active == 0) return 0;

    const double a3 = a * a * a;
    const double G_eff = config.G / a3;
    const double rho_to_nH =
        (config.unit_density_cgs * Constants::X_MASS_FRAC) /
        (Constants::M_P_CGS * a3);
    const double three_H_code = 3.0 * H;
    const double u_sf_max = Thermodynamics::get_internal_energy_from_temp(
        config.sf_max_temp_k, a, config);
    const double eos_margin_factor =
        std::pow(10.0, config.sf_eos_temp_margin_dex);

    const uint64_t seed_u64 = static_cast<uint64_t>(config.seed);
    const uint64_t time_key = (gas.ti_global_time != 0)
                                  ? gas.ti_global_time
                                  : (++fallback_call_counter);

    std::vector<size_t> to_remove;

#pragma omp parallel if (num_active >= 1024)
    {
        std::vector<size_t> local_remove;

#pragma omp for schedule(static) nowait
        for (size_t k = 0; k < num_active; ++k) {
            size_t i = static_cast<size_t>(gas.active_indices[k]);

            const double rho_code = gas.rho[i];
            if (rho_code <= config.density_floor) continue;

            // Cosmological overdensity threshold (prevents high-z IGM SF)
            if (mean_gas_density_code > 0.0 &&
                (rho_code / mean_gas_density_code) <
                    config.sf_overdensity_threshold) {
                continue;
            }

            // Physical hydrogen number density threshold
            const double nH_cgs = rho_code * rho_to_nH;
            if (nH_cgs < config.sf_density_threshold_cgs) continue;

            // Thermal threshold: fixed temperature ceiling, or margin above
            // the local polytrope when the effective EOS is enabled
            double u_max_allowed = u_sf_max;
            if (config.use_effective_eos) {
                const double u_eos =
                    Thermodynamics::get_eos_u_code(rho_code, a, config);
                u_max_allowed = std::max(u_sf_max, u_eos * eos_margin_factor);
            }
            if (gas.u[i] > u_max_allowed) continue;

            // Physical converging flow check (div_r(v_phys) = 3H +
            // div_x(v_code) < 0)
            if (config.sf_require_converging_flow) {
                const double div_v_phys = three_H_code + gas.grad_vx[i].x() +
                                          gas.grad_vy[i].y() +
                                          gas.grad_vz[i].z();
                if (div_v_phys >= 0.0) continue;
            }

            // Local dynamical time (code units) and conversion probability
            const double t_dyn = 1.0 / std::sqrt(4.0 * M_PI * G_eff * rho_code);
            const double dt_particle =
                gas.ti_step[i] * config.timebase_to_float;
            const double p_sf =
                1.0 - std::exp(-config.sf_efficiency * (dt_particle / t_dyn));

            const double u_rand = RandomUtils::uniform01_from_hash(
                seed_u64, RandomUtils::StarFormationDraw, time_key, gas.id[i]);

            if (u_rand < p_sf) {
                local_remove.push_back(i);
            }
        }

        if (!local_remove.empty()) {
#pragma omp critical
            {
                to_remove.insert(to_remove.end(), local_remove.begin(),
                                 local_remove.end());
            }
        }
    }

    if (!to_remove.empty()) {
        // Deterministic index order
        std::sort(to_remove.begin(), to_remove.end());

        double step_ke_transfer = 0.0;
        double step_thermal_loss = 0.0;

        for (const size_t i : to_remove) {
            stars.add_particle(
                gas.pos_x[i], gas.pos_y[i], gas.pos_z[i], gas.vel_x[i],
                gas.vel_y[i], gas.vel_z[i], gas.acc_x[i], gas.acc_y[i],
                gas.acc_z[i], gas.acc_pm_x[i], gas.acc_pm_y[i], gas.acc_pm_z[i],
                gas.mass[i], gas.metal_frac[i], t, gas.ti_step[i],
                gas.ti_current[i], gas.ti_end[i], gas.is_active[i], gas.id[i]);

            const double m = gas.mass[i];
            const double ke =
                0.5 * m *
                (gas.vel_x[i] * gas.vel_x[i] + gas.vel_y[i] * gas.vel_y[i] +
                 gas.vel_z[i] * gas.vel_z[i]);
            step_ke_transfer += ke;
            step_thermal_loss += m * gas.u[i];
        }

        gas.budget.sf_ke_transfer -= step_ke_transfer;
        gas.budget.sf_thermal_loss += step_thermal_loss;
        stars.budget.sf_ke_transfer += step_ke_transfer;

        gas.remove_particles(to_remove);

        if (config.individual_particle_timesteps && gas.num_particles > 0) {
            gas.build_lbvh(config);
        }
    }

    return to_remove.size();
}
