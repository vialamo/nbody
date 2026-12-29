#include "thermodynamics.h"

#include <cstdint>

#include "constants.h"
#include "cosmology.h"
#include "gas.h"

namespace Thermodynamics {
double get_eos_u_code(double rho_code, double a, const Config& config) {
    if (!config.use_effective_eos || rho_code <= 0.0) return 0.0;

    // Cosmological overdensity check (protects high-z IGM)
    if (config.mean_gas_density_code > 0.0 &&
        (rho_code / config.mean_gas_density_code) <
            config.eos_overdensity_threshold) {
        return 0.0;
    }

    // Physical hydrogen number density check
    const double a3 = a * a * a;
    const double nH_cgs = rho_code *
                          (config.unit_density_cgs * Constants::X_MASS_FRAC) /
                          (Constants::M_P_CGS * a3);

    if (nH_cgs < config.eos_density_threshold_cgs) return 0.0;

    // Polytropic effective temperature
    const double ratio = nH_cgs / config.eos_density_threshold_cgs;
    const double T_eos_eff =
        config.eos_temp_k * std::pow(ratio, config.eos_gamma - 1.0);

    // Convert to comoving code specific internal energy:
    // u_eos = P_eos / ((gamma - 1) * rho)
    const double gamma_minus_1 = config.gamma - 1.0;
    const double v_unit_sq =
        config.unit_velocity_cgs * config.unit_velocity_cgs;
    return (Constants::K_B_CGS * T_eos_eff) /
           (gamma_minus_1 * config.eos_mu * Constants::M_P_CGS * v_unit_sq * a *
            a);
}

double get_eos_pressure_code(double rho_code, double a, const Config& config) {
    if (!config.use_effective_eos || rho_code <= 0.0) return 0.0;
    return (config.gamma - 1.0) * rho_code *
           get_eos_u_code(rho_code, a, config);
}

double get_effective_u_floor(double rho_code, double a, const Config& config) {
    return std::max(get_u_floor(a, config),
                    get_eos_u_code(rho_code, a, config));
}

void initialize_primitive_variables(GasParticleSystem& gas,
                                    const Config& config, double a) {
    size_t num_active = gas.get_num_active();
    if (num_active == 0) return;

    const double gamma_minus_1 = config.gamma - 1.0;

    // Calculate the physical internal energy floor
    const double u_floor = get_u_floor(a, config);

    double step_floor_heating = 0.0;

#pragma omp parallel for simd reduction(+ : step_floor_heating) schedule(static)
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = gas.active_indices[k];

        // Enforce density and metallicity floors/bounds
        gas.rho[i] = std::max(gas.rho[i], config.density_floor);
        gas.metal_frac[i] = std::max(0.0, std::min(gas.metal_frac[i], 1.0));

        const double u_eff_floor =
            std::max(u_floor, get_eos_u_code(gas.rho[i], a, config));

        // Enforce thermodynamic energy floor
        double u_temp = gas.u[i];
        if (u_temp < u_eff_floor) {
            double injected_u = u_eff_floor - u_temp;
            step_floor_heating += injected_u * gas.mass[i];

            u_temp = u_eff_floor;
            gas.u[i] = u_temp;
            gas.total_energy[i] += injected_u;
        }

        // Sync entropy and pressure to the current valid state
        gas.entropy[i] =
            gamma_minus_1 * u_temp / std::pow(gas.rho[i], gamma_minus_1);
        gas.pressure[i] = gamma_minus_1 * gas.rho[i] * u_temp;
    }

    gas.budget.floor_injection += step_floor_heating;
}

void predict_primitive_variables(GasParticleSystem& gas, const Config& config,
                                 double a, uint64_t ti_dt) {
    if (gas.num_particles == 0) return;

    const double gamma_minus_1 = config.gamma - 1.0;
    const double three_gamma_minus_1 = 3.0 * config.gamma - 1.0;
    const double tb = config.timebase_to_float;
    const double half_dt_sub = 0.5 * static_cast<double>(ti_dt) * tb;

#pragma omp parallel
    {
        uint64_t cached_step = UINT64_MAX;
        uint64_t cached_start = UINT64_MAX;
        uint8_t cached_active = 255;

        double cached_a_pred = a;
        double cached_vel_drag_from_mid = 1.0;
        double cached_accel_drag_from_start = 1.0;
        double cached_exp_rescale = 1.0;

#pragma omp for schedule(static)
        for (size_t i = 0; i < gas.num_particles; ++i) {
            const uint8_t active = gas.is_active[i];
            const uint64_t step_ti = gas.ti_step[i];
            const uint64_t ti_start = (gas.ti_end[i] >= step_ti)
                                          ? (gas.ti_end[i] - step_ti)
                                          : 0ULL;
            const uint64_t ti_elapsed = (gas.ti_global_time > ti_start)
                                            ? (gas.ti_global_time - ti_start)
                                            : 0ULL;

            const double dt_elapsed = static_cast<double>(ti_elapsed) * tb;
            const double half_dt_step =
                0.5 * static_cast<double>(step_ti) * tb;

            // Active particles predict to their own step midpoint t_mid;
            // sleeping particles predict to the current sub-step midpoint
            const double dt_pred_hydro =
                active ? half_dt_step
                       : std::max(0.0, dt_elapsed - half_dt_sub);

            // gas.vel_* already includes +half_dt_step of gravity from Kick 1
            const double dt_pred_grav = dt_pred_hydro - half_dt_step;

            if (step_ti != cached_step || ti_start != cached_start ||
                active != cached_active) {
                cached_step = step_ti;
                cached_start = ti_start;
                cached_active = active;

                if (config.expanding_universe && step_ti > 0) {
                    const double t_start = static_cast<double>(ti_start) * tb;
                    const double t_mid = t_start + half_dt_step;
                    const double t_pred = t_start + dt_pred_hydro;

                    const double a_start =
                        Cosmology::get_scale_factor(t_start, config);
                    const double a_mid =
                        Cosmology::get_scale_factor(t_mid, config);
                    const double a_pred =
                        active ? a_mid
                               : Cosmology::get_scale_factor(t_pred, config);

                    cached_a_pred = a_pred;

                    const double ratio_start_pred =
                        (a_pred > 0.0) ? (a_start / a_pred) : 1.0;
                    cached_accel_drag_from_start =
                        ratio_start_pred * ratio_start_pred;

                    if (active) {
                        cached_vel_drag_from_mid = 1.0;
                        cached_exp_rescale = 1.0;
                    } else {
                        const double ratio_mid_pred =
                            (a_pred > 0.0) ? (a_mid / a_pred) : 1.0;
                        cached_vel_drag_from_mid =
                            ratio_mid_pred * ratio_mid_pred;
                        cached_exp_rescale =
                            std::pow(ratio_mid_pred, three_gamma_minus_1);
                    }
                } else {
                    cached_a_pred = a;
                    cached_vel_drag_from_mid = 1.0;
                    cached_accel_drag_from_start = 1.0;
                    cached_exp_rescale = 1.0;
                }
            }

            gas.vel_x_pred[i] =
                cached_vel_drag_from_mid * gas.vel_x[i] +
                cached_accel_drag_from_start *
                    (gas.acc_x[i] * dt_pred_grav +
                     gas.hydro_acc_x[i] * dt_pred_hydro);
            gas.vel_y_pred[i] =
                cached_vel_drag_from_mid * gas.vel_y[i] +
                cached_accel_drag_from_start *
                    (gas.acc_y[i] * dt_pred_grav +
                     gas.hydro_acc_y[i] * dt_pred_hydro);
            gas.vel_z_pred[i] =
                cached_vel_drag_from_mid * gas.vel_z[i] +
                cached_accel_drag_from_start *
                    (gas.acc_z[i] * dt_pred_grav +
                     gas.hydro_acc_z[i] * dt_pred_hydro);

            // Midpoint adiabatic pressure: geometric mean of pre-drift Kick-1
            // pressure and post-drift adiabatic pressure (alpha_P = 1/2)
            const double p_start = gas.pressure[i];
            const double u_adia_end = gas.entropy[i] *
                                      std::pow(gas.rho[i], gamma_minus_1) /
                                      gamma_minus_1;
            const double p_adia_end = gamma_minus_1 * gas.rho[i] * u_adia_end;
            const double p_pred =
                std::sqrt(std::max(0.0, p_start * p_adia_end)) *
                cached_exp_rescale;

            const double u_eff_floor =
                get_effective_u_floor(gas.rho[i], cached_a_pred, config);
            const double p_eff_floor = gamma_minus_1 * gas.rho[i] * u_eff_floor;
            gas.pressure_pred[i] = std::max(p_pred, p_eff_floor);
        }
    }
}

double get_u_floor(double a, const Config& config) {
    double u_floor =
        get_internal_energy_from_temp(config.temp_floor_k, a, config);
    return u_floor;
}

double get_pressure_floor(double a, const Config& config) {
    double u_floor = get_u_floor(a, config);
    double gamma_minus_1 = config.gamma - 1.0;
    double pressure_floor = gamma_minus_1 * config.density_floor * u_floor;
    return pressure_floor;
}

void kick_particle_thermodynamics(GasParticleSystem& gas, size_t i,
                                  double ke_spec, double grav_work,
                                  double drag_work, double dt,
                                  double expansion_factor, double a,
                                  const Config& config, bool is_kick1,
                                  KickWork& work) {
    (void)dt;
    constexpr double min_energy = 0.0;
    const double gamma_minus_1 = config.gamma - 1.0;
    const double m = gas.mass[i];
    const double rho = gas.rho[i];

    work.entropy_energy = 0.0;
    work.def_energy = 0.0;
    work.injected_energy = 0.0;

    if (is_kick1) {
        // Kick 1 has no hydro fluxes: apply exact adiabatic expansion cooling
        // directly to avoid (u + ke_spec) - ke_spec roundoff noise
        const double u_cooling = gas.u[i] * expansion_factor;
        work.exp_work = -drag_work + (u_cooling * m);

        gas.u[i] = std::max(gas.u[i] - u_cooling, min_energy);
        gas.total_energy[i] = gas.u[i] + ke_spec;
    } else {
        // Kick 2: arbitrate conservative total energy, explicit internal
        // energy (Dual Energy), and optional adiabatic entropy fallback
        const double u_post_hydro =
            std::max(gas.u[i] + gas.hydro_du[i], min_energy);
        double u_cooling = u_post_hydro * expansion_factor;

        double u_raw = std::max(u_post_hydro - u_cooling, min_energy);
        work.exp_work = -drag_work + (u_cooling * m);

        double e_tot_post = gas.total_energy[i] + gas.hydro_de[i] +
                            (grav_work / m) + (drag_work / m) - u_cooling;
        e_tot_post = std::max(e_tot_post, min_energy);

        gas.hydro_du[i] = 0.0;
        gas.hydro_de[i] = 0.0;

        double u_cons = e_tot_post - ke_spec;

        // Gravity Noise Thresholding
        double a_grav_mag = std::sqrt(gas.acc_x[i] * gas.acc_x[i] +
                                      gas.acc_y[i] * gas.acc_y[i] +
                                      gas.acc_z[i] * gas.acc_z[i]);
        double delta_E_grav = a_grav_mag * gas.h[i];

        // Arbitration (DEF & Entropy Switch)
        const double thresh_trunc =
            config.dual_energy_threshold * (ke_spec + delta_E_grav);
        const double thresh_grav = config.entropy_switch_agrav * delta_E_grav;
        const double thresh_kin =
            config.entropy_switch_akin * (gas.max_rel_ke[i] + u_raw);

        if (u_raw > thresh_trunc && u_cons > min_energy) {
            // NORMAL REGIME (Shocked/Hot): derive 'u' from the integrated total
            // energy
            gas.u[i] = std::max(u_cons, min_energy);
            gas.total_energy[i] = e_tot_post;
        } else if ((config.entropy_switch_akin > 0.0 && u_raw < thresh_kin) ||
                   (config.entropy_switch_agrav > 0.0 && u_raw < thresh_grav)) {
            // ENTROPY FALLBACK (Cold/Smooth): Flow is adiabatic but
            // kinetic/gravitational noise is high. Recover 'u' from entropy
            double u_clean =
                gas.entropy[i] * std::pow(rho, gamma_minus_1) / gamma_minus_1;
            u_clean -= (u_clean * expansion_factor);

            work.entropy_energy = (u_clean - u_cons) * m;
            gas.u[i] = std::max(u_clean, min_energy);
            gas.total_energy[i] = gas.u[i] + ke_spec;
        } else {
            // DUAL ENERGY FORMALISM (Intermediate): Truncation error ruins
            // conservative subtraction. Trust explicitly integrated 'u_raw'
            work.def_energy = (u_raw - u_cons) * m;
            gas.u[i] = u_raw;
            gas.total_energy[i] = gas.u[i] + ke_spec;
        }
    }

    // Apply Thermodynamic Floor
    const double u_eff_floor = get_effective_u_floor(rho, a, config);
    if (gas.u[i] < u_eff_floor) {
        double injected = u_eff_floor - gas.u[i];
        work.injected_energy = injected * m;
        gas.u[i] = u_eff_floor;
        gas.total_energy[i] += injected;
    }

    // Finalize Entropy and Pressure to match internal energy
    gas.entropy[i] = gamma_minus_1 * gas.u[i] / std::pow(rho, gamma_minus_1);
    gas.pressure[i] = gamma_minus_1 * rho * gas.u[i];
}

}  // namespace Thermodynamics
