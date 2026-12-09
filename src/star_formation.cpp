#include "star_formation.h"

#include <cmath>
#include <vector>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "star.h"
#include "thermodynamics.h"

// Stinson et al. (2006)
// Star Formation and Feedback in SPH Simulations
// arXiv:astro-ph/0602350

StarFormation::StarFormation(const Config& config) : rng(config.seed) {}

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

    std::vector<size_t> to_remove;
    double step_ke_transfer = 0.0;
    double step_thermal_loss = 0.0;

    // Serial loop over active gas particles keeps RNG 100% deterministic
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

        // Temperature threshold
        const double T_k =
            Thermodynamics::get_temp_from_internal_energy(gas.u[i], a, config);
        if (T_k > config.sf_max_temp_k) continue;

        // Physical converging flow check (div_r(v_phys) = 3H + div_x(v_code) <
        // 0)
        if (config.sf_require_converging_flow) {
            const double div_v_phys = three_H_code + gas.grad_vx[i].x() +
                                      gas.grad_vy[i].y() + gas.grad_vz[i].z();
            if (div_v_phys >= 0.0) continue;
        }

        // Local dynamical time (code units) and conversion probability
        const double t_dyn = 1.0 / std::sqrt(4.0 * M_PI * G_eff * rho_code);
        const double dt_particle = gas.ti_step[i] * config.timebase_to_float;
        const double p_sf =
            1.0 - std::exp(-config.sf_efficiency * (dt_particle / t_dyn));

        if (uniform_dist(rng) < p_sf) {
            // Convert gas particle i into a star particle
            stars.add_particle(
                gas.pos_x[i], gas.pos_y[i], gas.pos_z[i], gas.vel_x[i],
                gas.vel_y[i], gas.vel_z[i], gas.acc_x[i], gas.acc_y[i],
                gas.acc_z[i], gas.acc_pm_x[i], gas.acc_pm_y[i], gas.acc_pm_z[i],
                gas.mass[i], gas.metal_frac[i], t, gas.ti_step[i],
                gas.ti_current[i], gas.ti_end[i], gas.is_active[i]);

            // Track energy removed from gas and transferred to stars
            const double m = gas.mass[i];
            const double ke =
                0.5 * m *
                (gas.vel_x[i] * gas.vel_x[i] + gas.vel_y[i] * gas.vel_y[i] +
                 gas.vel_z[i] * gas.vel_z[i]);
            step_ke_transfer += ke;
            step_thermal_loss += m * gas.u[i];

            to_remove.push_back(i);
        }
    }

    if (!to_remove.empty()) {
        gas.budget.sf_ke_transfer -= step_ke_transfer;
        gas.budget.sf_thermal_loss += step_thermal_loss;
        stars.budget.sf_ke_transfer += step_ke_transfer;

        gas.remove_particles(to_remove);
    }

    return to_remove.size();
}
