#include "integrator.h"

#include <omp.h>

#include "config.h"
#include "cooling.h"
#include "cosmology.h"
#include "density.h"
#include "diagnostics.h"
#include "dm.h"
#include "gravity.h"
#include "hydro.h"
#include "pm.h"
#include "star_formation.h"
#include "state.h"
#include "thermodynamics.h"
#include "types.h"

namespace {
inline double get_particle_kick_half_dt(const Config& config,
                                        uint64_t ti_global_time,
                                        uint64_t ti_dt_macro, uint64_t ti_end,
                                        uint64_t ti_step, bool is_kick1) {
    double dt_step = ti_step * config.timebase_to_float;
    if (!config.individual_particle_timesteps) return dt_step / 2.0;

    uint64_t ti_start = ti_end - ti_step;
    bool do_kick = false;

    if (is_kick1) {
        // KICK 1: Particle's step started when this macro-step started
        do_kick = (ti_start == (ti_global_time - ti_dt_macro));
    } else {
        // KICK 2: Particle's step ends right now
        do_kick = (ti_end == ti_global_time);
    }

    return do_kick ? (dt_step / 2.0) : 0.0;
}

struct KickResult {
    double ke_spec;
    double grav_work;
    double drag_work;
};

inline KickResult apply_velocity_kicks(GasParticleSystem& gas, size_t i,
                                       double dt, double drag_factor,
                                       bool is_kick1) {
    KickResult res;
    const double m = gas.mass[i];

    // Cache old velocities
    double vx_old = gas.vel_x[i];
    double vy_old = gas.vel_y[i];
    double vz_old = gas.vel_z[i];

    double ke_old =
        0.5 * m * (vx_old * vx_old + vy_old * vy_old + vz_old * vz_old);

    // Gravity-only integration (for diagnostics)
    double vx_g = vx_old + gas.acc_x[i] * dt;
    double vy_g = vy_old + gas.acc_y[i] * dt;
    double vz_g = vz_old + gas.acc_z[i] * dt;
    double ke_g = 0.5 * m * (vx_g * vx_g + vy_g * vy_g + vz_g * vz_g);
    res.grav_work = ke_g - ke_old;

    // Total physical integration (Gravity + Hydro)
    double vx_phys = vx_g + (!is_kick1 ? gas.hydro_dv_x[i] : 0.0);
    double vy_phys = vy_g + (!is_kick1 ? gas.hydro_dv_y[i] : 0.0);
    double vz_phys = vz_g + (!is_kick1 ? gas.hydro_dv_z[i] : 0.0);
    double ke_phys =
        0.5 * m * (vx_phys * vx_phys + vy_phys * vy_phys + vz_phys * vz_phys);

    if (!is_kick1) {
        gas.hydro_dv_x[i] = 0.0;
        gas.hydro_dv_y[i] = 0.0;
        gas.hydro_dv_z[i] = 0.0;
    }

    // Cosmological drag applied directly to the global arrays
    gas.vel_x[i] = vx_phys * drag_factor;
    gas.vel_y[i] = vy_phys * drag_factor;
    gas.vel_z[i] = vz_phys * drag_factor;

    double ke_new = 0.5 * m *
                    (gas.vel_x[i] * gas.vel_x[i] + gas.vel_y[i] * gas.vel_y[i] +
                     gas.vel_z[i] * gas.vel_z[i]);

    res.drag_work = ke_new - ke_phys;
    res.ke_spec = ke_new / m;

    return res;
}

void apply_collisionless_kick(ParticleView p, uint64_t ti_dt, double a,
                              double H, const Config& config, bool is_kick1) {
    if (p.num_particles == 0) return;

    double step_grav_work = 0.0;
    double step_exp_work = 0.0;
    const size_t n = p.num_particles;

#pragma omp parallel for reduction(+ : step_grav_work, step_exp_work) \
    schedule(static)
    for (size_t i = 0; i < n; i++) {
        double half_dt =
            get_particle_kick_half_dt(config, p.ti_global_time, ti_dt,
                                      p.ti_end[i], p.ti_step[i], is_kick1);

        if (half_dt <= 0.0) continue;

        double drag_factor = 1.0;
        if (H > 0.0 && a > 0.0) {
            double a_next = a + a * H * half_dt;
            drag_factor = (a / a_next) * (a / a_next);
        }

        double m = p.mass[i];
        double vx_old = p.vel_x[i];
        double vy_old = p.vel_y[i];
        double vz_old = p.vel_z[i];

        double vx_g = vx_old + p.acc_x[i] * half_dt;
        double vy_g = vy_old + p.acc_y[i] * half_dt;
        double vz_g = vz_old + p.acc_z[i] * half_dt;

        double ke_old =
            0.5 * m * (vx_old * vx_old + vy_old * vy_old + vz_old * vz_old);
        double ke_g = 0.5 * m * (vx_g * vx_g + vy_g * vy_g + vz_g * vz_g);
        step_grav_work += (ke_g - ke_old);

        double vx_new = vx_g * drag_factor;
        double vy_new = vy_g * drag_factor;
        double vz_new = vz_g * drag_factor;

        double ke_new =
            0.5 * m * (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new);
        step_exp_work += (ke_g - ke_new);

        p.vel_x[i] = vx_new;
        p.vel_y[i] = vy_new;
        p.vel_z[i] = vz_new;
    }

    p.budget->gravitational_work += step_grav_work;
    p.budget->expansion_work += step_exp_work;
}

void apply_species_drift(ParticleView p, const Config& config) {
    if (p.num_particles == 0) return;

    const double inv_domain_x = 1.0 / config.domain_size.x;
    const double inv_domain_y = 1.0 / config.domain_size.y;
    const double inv_domain_z = 1.0 / config.domain_size.z;
    const size_t n = p.num_particles;

#pragma omp parallel for simd schedule(static)
    for (size_t i = 0; i < n; i++) {
        if (p.ti_global_time <= p.ti_current[i]) continue;

        uint64_t ti_drift = p.ti_global_time - p.ti_current[i];
        double drift_dt = ti_drift * config.timebase_to_float;

        double nx = p.pos_x[i] + p.vel_x[i] * drift_dt;
        double ny = p.pos_y[i] + p.vel_y[i] * drift_dt;
        double nz = p.pos_z[i] + p.vel_z[i] * drift_dt;

        p.pos_x[i] = nx - config.domain_size.x * std::floor(nx * inv_domain_x);
        p.pos_y[i] = ny - config.domain_size.y * std::floor(ny * inv_domain_y);
        p.pos_z[i] = nz - config.domain_size.z * std::floor(nz * inv_domain_z);

        p.ti_current[i] = p.ti_global_time;
    }
}

void apply_drift(SimState& state, const Config& config, Diagnostics& diag) {
    apply_species_drift(state.dm.view(), config);
    apply_species_drift(state.gas.view(), config);
    apply_species_drift(state.stars.view(), config);
}

void update_timesteps(SimState& state, const Config& config) {
    state.dm.update_particle_timesteps(config, state.gravity.softening_length,
                                       state.hubble_param);
    state.gas.update_particle_timesteps(config, state.gravity.softening_length,
                                        state.hubble_param);
    state.stars.update_particle_timesteps(
        config, state.gravity.softening_length, state.hubble_param);
}

void enforce_boundary_conditions(SimState& state, const Config& config) {
    // For sod test, keep boundaries static
    if (config.initial_setup == InitialSetup::SodShockTube) {
        auto& gas = state.gas;
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < gas.num_particles; ++i) {
            if (gas.pos_x[i] < 0.05 * config.domain_size.x ||
                gas.pos_x[i] > 0.95 * config.domain_size.x) {
                gas.hydro_acc_x[i] = 0.0;
                gas.hydro_acc_y[i] = 0.0;
                gas.hydro_acc_z[i] = 0.0;
                gas.du_dt[i] = 0.0;
                gas.hydro_dv_x[i] = 0.0;
                gas.hydro_dv_y[i] = 0.0;
                gas.hydro_dv_z[i] = 0.0;
                gas.hydro_du[i] = 0.0;
                gas.hydro_de[i] = 0.0;
            }
        }
    }
}
}  // namespace

void Integrator::kick_wakeup_catchup(GasParticleSystem& gas, size_t i,
                                     double dt_actual, double a, double H,
                                     const Config& config) {
    // Kinematic update using continuous rates computed before sleep
    gas.vel_x[i] += (gas.acc_x[i] + gas.hydro_acc_x[i]) * dt_actual;
    gas.vel_y[i] += (gas.acc_y[i] + gas.hydro_acc_y[i]) * dt_actual;
    gas.vel_z[i] += (gas.acc_z[i] + gas.hydro_acc_z[i]) * dt_actual;

    // Apply Hubble Drag
    double drag_factor = 1.0;
    double expansion_factor = 0.0;
    Cosmology::compute_step_factors(a, H, dt_actual, config.gamma, drag_factor,
                                    expansion_factor);

    gas.vel_x[i] *= drag_factor;
    gas.vel_y[i] *= drag_factor;
    gas.vel_z[i] *= drag_factor;

    Thermodynamics::kick_wakeup_catchup(gas, i, a, dt_actual, expansion_factor,
                                        config);
}

void Integrator::apply_gas_kick(GasParticleSystem& gas, uint64_t ti_dt,
                                double a, double H, const Config& config,
                                bool is_kick1) {
    double step_grav_work = 0.0;
    double step_exp_work = 0.0;
    double step_def_energy = 0.0;
    double step_entropy_energy = 0.0;
    double step_injected_energy = 0.0;
    const size_t n = gas.num_particles;

#pragma omp parallel for reduction(+ : step_grav_work, step_exp_work,        \
                                       step_def_energy, step_entropy_energy, \
                                       step_injected_energy) schedule(static)
    for (size_t i = 0; i < n; i++) {
        // Determine if this particle should be kicked based on timeline
        double half_dt =
            get_particle_kick_half_dt(config, gas.ti_global_time, ti_dt,
                                      gas.ti_end[i], gas.ti_step[i], is_kick1);

        if (half_dt <= 0.0) continue;

        if (is_kick1) {
            gas.snap_vel_x[i] = gas.vel_x[i];
            gas.snap_vel_y[i] = gas.vel_y[i];
            gas.snap_vel_z[i] = gas.vel_z[i];
            gas.snap_u[i] = gas.u[i];
            gas.snap_total_energy[i] = gas.total_energy[i];
            gas.snap_pressure[i] = gas.pressure[i];
            gas.snap_entropy[i] = gas.entropy[i];
        }

        Integrator::KickWork work;

        // Cosmological Factors
        double drag_factor, expansion_factor;
        Cosmology::compute_step_factors(a, H, half_dt, config.gamma,
                                        drag_factor, expansion_factor);

        // Kinematics (In-place velocity updates & mechanical work)
        auto kin = apply_velocity_kicks(gas, i, half_dt, drag_factor, is_kick1);
        work.grav_work = kin.grav_work;

        // Thermodynamic Update (In-place integration & arbitration)
        Thermodynamics::kick_particle_thermodynamics(
            gas, i, kin.ke_spec, kin.grav_work, kin.drag_work, half_dt,
            expansion_factor, a, config, is_kick1, work);

        // Passive scalar (metal) diffusion update
        if (!is_kick1) {
            gas.metal_frac[i] = std::clamp(
                gas.metal_frac[i] + gas.hydro_dM_Z[i] / gas.mass[i], 0.0, 1.0);
            gas.hydro_dM_Z[i] = 0.0;
        }

        // Accumulate local diagnostic work
        step_grav_work += work.grav_work;
        step_exp_work += work.exp_work;
        step_def_energy += work.def_energy;
        step_entropy_energy += work.entropy_energy;
        step_injected_energy += work.injected_energy;
    }

    // Update global diagnostics
    gas.budget.gravitational_work += step_grav_work;
    gas.budget.expansion_work += step_exp_work;
    gas.budget.def_switch += step_def_energy;
    gas.budget.entropy_switch += step_entropy_energy;
    gas.budget.floor_injection += step_injected_energy;
}

void Integrator::compute_forces(SimState& state, const Config& config,
                                Diagnostics& diag, bool force_pm) {
    // Update softening
    state.gravity.update_softening(state.scale_factor, config);

    // Build trees
    {
        ScopedTimer timer(diag, TimerRegion::Tree);
#ifndef USE_GPU
        state.dm.build_lbvh(config);
        state.stars.build_lbvh(config);
#endif
        state.gas.build_lbvh(config);
    }

    // PM
    {
        ScopedTimer timer(diag, TimerRegion::PM);
        if (config.use_pm) {
            const bool do_pm_step =
                force_pm || !config.individual_particle_timesteps ||
                ((state.ti_total_time % config.ti_pm_step) == 0);

            if (do_pm_step) {
                state.pm.bin_and_assign_mass(state, config);
                state.pm.compute_acceleration(state, config);
                state.pm.interpolate_forces(state, config);
            }
            // Seed active particles with their latest cached PM acceleration
            // before add_pp_accel (+=) adds the short-range PP acceleration
            state.gravity.seed_accels_from_pm(state);
        } else {
            state.gravity.reset_accels(state, config);
        }
    }

    {
        ScopedTimer timer(diag, TimerRegion::Density);
        if (config.use_adaptive_softening_dm) {
#ifdef GPU_CPU_PARALLEL_EXECUTION
            pp_worker.launch([&]() {
                state.gravity.compute_dm_density_and_h(state.dm, config, diag);
            });
#else
            state.gravity.compute_dm_density_and_h(state.dm, config, diag);
#endif
        }

        DensitySolver::compute_density_and_h(state.gas, config,
                                             state.gravity.softening_length);

#ifdef GPU_CPU_PARALLEL_EXECUTION
        if (config.use_adaptive_softening_dm) {
            pp_worker.wait();
        }
#endif
    }

    // PP
#ifdef GPU_CPU_PARALLEL_EXECUTION
    if (config.use_pp) {
        ScopedTimer timer(diag, TimerRegion::PP);
        pp_worker.launch([&]() {
            ScopedTimer pp_timer(diag, TimerRegion::PP_GPU);
            state.gravity.add_pp_accel(state.dm, state.gas, state.stars,
                                       state.scale_factor, config, diag);
        });
    }
#endif

    {
        ScopedTimer hydro_timer(diag, TimerRegion::Hydro);
        HydroSolver::step(state.gas, config, state.scale_factor);
    }

    if (config.use_pp) {
        ScopedTimer timer(diag, TimerRegion::PP);
#ifdef GPU_CPU_PARALLEL_EXECUTION
        pp_worker.wait();
#else
        state.gravity.add_pp_accel(state.dm, state.gas, state.stars,
                                   state.scale_factor, config, diag);
#endif
        state.gravity.map_results(state.dm, state.gas, state.stars, diag);
    }

    // Force boundary conditions
    enforce_boundary_conditions(state, config);
}

void Integrator::apply_kick(SimState& state, uint64_t ti_dt,
                            const Config& config, bool is_kick1) {
    apply_collisionless_kick(state.dm.view(), ti_dt, state.scale_factor,
                             state.hubble_param, config, is_kick1);
    apply_collisionless_kick(state.stars.view(), ti_dt, state.scale_factor,
                             state.hubble_param, config, is_kick1);

    apply_gas_kick(state.gas, ti_dt, state.scale_factor, state.hubble_param,
                   config, is_kick1);
}

void Integrator::KDK_step(SimState& state, uint64_t ti_dt, const Config& config,
                          Diagnostics& diag) {
    // Clock sync and wake-ups
    {
        ScopedTimer timer(diag, TimerRegion::Sync);
        state.dm.sync_and_activate(ti_dt, config);
        state.gas.sync_and_activate(*this, ti_dt, state.scale_factor,
                                    state.hubble_param, config);
        state.stars.sync_and_activate(ti_dt, config);
    }

    {
        ScopedTimer timer(diag, TimerRegion::KDK);

        // KICK 1 (Half step)
        apply_kick(state, ti_dt, config, true);

        // DRIFT
        apply_drift(state, config, diag);
    }

    // Update cosmology and compute forces
    state.ti_total_time += ti_dt;
    state.total_time = state.ti_total_time * config.timebase_to_float;

    Cosmology::update(state, config);
    compute_forces(state, config, diag);

    // KICK 2 (Half step)
    {
        ScopedTimer timer(diag, TimerRegion::KDK);
        apply_kick(state, ti_dt, config, false);
    }

    if (config.enable_cooling) {
        ScopedTimer timer(diag, TimerRegion::Cool);
        state.cooling.apply_cooling(state.gas, config, state.scale_factor);
    }

    if (config.enable_sn_feedback || config.enable_stellar_mass_return) {
        ScopedTimer timer(diag, TimerRegion::Stars);
        state.stellar_feedback.apply_feedback(state.stars, state.gas, config,
                                              state.total_time,
                                              state.scale_factor);
    }

    if (config.enable_star_formation) {
        ScopedTimer timer(diag, TimerRegion::Stars);
        state.star_formation.apply_star_formation(
            state.gas, state.stars, config, state.total_time,
            state.scale_factor, state.hubble_param,
            config.mean_gas_density_code);
    }

    // Time bin assignment
    {
        ScopedTimer timer(diag, TimerRegion::Timer);
        update_timesteps(state, config);
    }
}

void Integrator::initialize(SimState& state, const Config& config) {
    state.gravity.update_softening(state.scale_factor, config);
    state.gas.build_lbvh(config);

    DensitySolver::compute_density_and_h(state.gas, config,
                                         state.gravity.softening_length);

    Thermodynamics::initialize_primitive_variables(state.gas, config,
                                                   state.scale_factor);

    state.dm.sync_and_activate(0, config);
    state.gas.sync_and_activate(*this, 0, state.scale_factor,
                                state.hubble_param, config);
    state.stars.sync_and_activate(0, config);

    Diagnostics dummy_diag;
    compute_forces(state, config, dummy_diag, true);

    update_timesteps(state, config);

    state.gas.reset_accumulators();
}
