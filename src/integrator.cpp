#include "integrator.h"

#include <omp.h>

#include <cmath>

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
// Inside anonymous namespace in integrator.cpp:
inline bool get_particle_kick_window(const Config& config,
                                     uint64_t ti_global_time,
                                     uint64_t ti_dt_macro, uint64_t ti_end,
                                     uint64_t ti_step, bool is_kick1,
                                     uint64_t& ti_start_out, double& half_dt,
                                     double& t0, double& t1) {
    if (ti_step == 0) return false;

    const uint64_t ti_start = (ti_end >= ti_step) ? (ti_end - ti_step) : 0ULL;

    if (config.individual_particle_timesteps) {
        bool do_kick = false;
        if (is_kick1) {
            // KICK 1: Particle's step started when this macro-step started
            do_kick = (ti_global_time >= ti_dt_macro) &&
                      (ti_start == (ti_global_time - ti_dt_macro));
        } else {
            // KICK 2: Particle's step ends right now
            do_kick = (ti_end == ti_global_time);
        }
        if (!do_kick) return false;
    }

    const double tb = config.timebase_to_float;
    const double t_step_start = ti_start * tb;
    const double dt_step = ti_step * tb;

    ti_start_out = ti_start;
    half_dt = 0.5 * dt_step;

    if (is_kick1) {
        t0 = t_step_start;
        t1 = t_step_start + half_dt;
    } else {
        t0 = t_step_start + half_dt;
        t1 = t_step_start + dt_step;
    }
    return true;
}

struct KickResult {
    double ke_spec;
    double prov_ke_spec;
    double grav_work;
    double drag_work;
};

inline KickResult apply_velocity_kicks(GasParticleSystem& gas, size_t i,
                                       double dt, double drag_factor,
                                       bool is_kick1) {
    KickResult res;
    const double m = gas.mass[i];

    const double vx_old = gas.vel_x[i];
    const double vy_old = gas.vel_y[i];
    const double vz_old = gas.vel_z[i];
    const double ke_old =
        0.5 * m * (vx_old * vx_old + vy_old * vy_old + vz_old * vz_old);

    if (is_kick1) {
        // Kick 1: Gravity half-kick at t_start -> Hubble drag [t_start, t_mid]
        // -> Provisional dragged hydro half-kick for 2nd-order drift
        const double vx_g = vx_old + gas.acc_x[i] * dt;
        const double vy_g = vy_old + gas.acc_y[i] * dt;
        const double vz_g = vz_old + gas.acc_z[i] * dt;
        const double ke_g = 0.5 * m * (vx_g * vx_g + vy_g * vy_g + vz_g * vz_g);
        res.grav_work = ke_g - ke_old;

        const double vx_d = vx_g * drag_factor;
        const double vy_d = vy_g * drag_factor;
        const double vz_d = vz_g * drag_factor;
        const double ke_d = 0.5 * m * (vx_d * vx_d + vy_d * vy_d + vz_d * vz_d);
        res.drag_work = ke_d - ke_g;

        const double dv_hx = (gas.hydro_acc_x[i] * dt) * drag_factor;
        const double dv_hy = (gas.hydro_acc_y[i] * dt) * drag_factor;
        const double dv_hz = (gas.hydro_acc_z[i] * dt) * drag_factor;

        gas.hydro_kick1_dv_x[i] = dv_hx;
        gas.hydro_kick1_dv_y[i] = dv_hy;
        gas.hydro_kick1_dv_z[i] = dv_hz;

        gas.vel_x[i] = vx_d + dv_hx;
        gas.vel_y[i] = vy_d + dv_hy;
        gas.vel_z[i] = vz_d + dv_hz;

        const double ke_new =
            0.5 * m *
            (gas.vel_x[i] * gas.vel_x[i] + gas.vel_y[i] * gas.vel_y[i] +
             gas.vel_z[i] * gas.vel_z[i]);
        res.prov_ke_spec = (ke_new - ke_d) / m;
        res.ke_spec = ke_new / m;
    } else {
        // Kick 2: Back out provisional Kick-1 hydro kick -> Apply pairwise
        // Riemann impulse at t_mid -> Hubble drag [t_mid, t_end] -> Gravity
        const double vx_base = vx_old - gas.hydro_kick1_dv_x[i];
        const double vy_base = vy_old - gas.hydro_kick1_dv_y[i];
        const double vz_base = vz_old - gas.hydro_kick1_dv_z[i];
        const double ke_base =
            0.5 * m *
            (vx_base * vx_base + vy_base * vy_base + vz_base * vz_base);
        res.prov_ke_spec = (ke_base - ke_old) / m;

        gas.hydro_kick1_dv_x[i] = 0.0;
        gas.hydro_kick1_dv_y[i] = 0.0;
        gas.hydro_kick1_dv_z[i] = 0.0;

        const double vx_h = vx_base + gas.hydro_dv_x[i];
        const double vy_h = vy_base + gas.hydro_dv_y[i];
        const double vz_h = vz_base + gas.hydro_dv_z[i];
        const double ke_h = 0.5 * m * (vx_h * vx_h + vy_h * vy_h + vz_h * vz_h);

        gas.hydro_dv_x[i] = 0.0;
        gas.hydro_dv_y[i] = 0.0;
        gas.hydro_dv_z[i] = 0.0;

        const double vx_d = vx_h * drag_factor;
        const double vy_d = vy_h * drag_factor;
        const double vz_d = vz_h * drag_factor;
        const double ke_d = 0.5 * m * (vx_d * vx_d + vy_d * vy_d + vz_d * vz_d);
        res.drag_work = ke_d - ke_h;

        gas.vel_x[i] = vx_d + gas.acc_x[i] * dt;
        gas.vel_y[i] = vy_d + gas.acc_y[i] * dt;
        gas.vel_z[i] = vz_d + gas.acc_z[i] * dt;

        const double ke_new =
            0.5 * m *
            (gas.vel_x[i] * gas.vel_x[i] + gas.vel_y[i] * gas.vel_y[i] +
             gas.vel_z[i] * gas.vel_z[i]);
        res.grav_work = ke_new - ke_d;
        res.ke_spec = ke_new / m;
    }

    return res;
}

void apply_collisionless_kick(ParticleView p, uint64_t ti_dt,
                              const Config& config, bool is_kick1) {
    if (p.num_particles == 0) return;

    double step_grav_work = 0.0;
    double step_exp_work = 0.0;
    const size_t n = p.num_particles;

#pragma omp parallel reduction(+ : step_grav_work, step_exp_work)
    {
        uint64_t cached_step = 0;
        uint64_t cached_start = 0;
        double cached_drag = 1.0;
        double dummy_exp = 0.0;

#pragma omp for schedule(static)
        for (size_t i = 0; i < n; i++) {
            uint64_t ti_start = 0;
            double half_dt = 0.0, t0 = 0.0, t1 = 0.0;
            if (!get_particle_kick_window(config, p.ti_global_time, ti_dt,
                                          p.ti_end[i], p.ti_step[i], is_kick1,
                                          ti_start, half_dt, t0, t1)) {
                continue;
            }

            if (p.ti_step[i] != cached_step || ti_start != cached_start) {
                Cosmology::compute_step_factors(t0, t1, config, cached_drag,
                                                dummy_exp);
                cached_step = p.ti_step[i];
                cached_start = ti_start;
            }
            const double drag_factor = cached_drag;

            const double m = p.mass[i];
            const double vx_old = p.vel_x[i];
            const double vy_old = p.vel_y[i];
            const double vz_old = p.vel_z[i];
            const double ke_old =
                0.5 * m * (vx_old * vx_old + vy_old * vy_old + vz_old * vz_old);

            if (is_kick1) {
                const double vx_g = vx_old + p.acc_x[i] * half_dt;
                const double vy_g = vy_old + p.acc_y[i] * half_dt;
                const double vz_g = vz_old + p.acc_z[i] * half_dt;
                const double ke_g =
                    0.5 * m * (vx_g * vx_g + vy_g * vy_g + vz_g * vz_g);
                step_grav_work += (ke_g - ke_old);

                const double vx_new = vx_g * drag_factor;
                const double vy_new = vy_g * drag_factor;
                const double vz_new = vz_g * drag_factor;
                const double ke_new =
                    0.5 * m *
                    (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new);
                step_exp_work += (ke_g - ke_new);

                p.vel_x[i] = vx_new;
                p.vel_y[i] = vy_new;
                p.vel_z[i] = vz_new;
            } else {
                const double vx_d = vx_old * drag_factor;
                const double vy_d = vy_old * drag_factor;
                const double vz_d = vz_old * drag_factor;
                const double ke_d =
                    0.5 * m * (vx_d * vx_d + vy_d * vy_d + vz_d * vz_d);
                step_exp_work += (ke_old - ke_d);

                const double vx_new = vx_d + p.acc_x[i] * half_dt;
                const double vy_new = vy_d + p.acc_y[i] * half_dt;
                const double vz_new = vz_d + p.acc_z[i] * half_dt;
                const double ke_new =
                    0.5 * m *
                    (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new);
                step_grav_work += (ke_new - ke_d);

                p.vel_x[i] = vx_new;
                p.vel_y[i] = vy_new;
                p.vel_z[i] = vz_new;
            }
        }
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

KickWork Integrator::compute_kick1_work_from_snap(GasParticleSystem& gas,
                                                  size_t i, double a_curr,
                                                  const Config& config) {
    const uint64_t ti_step_old = gas.ti_step[i];
    if (ti_step_old == 0) return {};

    const uint64_t ti_start =
        (gas.ti_end[i] >= ti_step_old) ? (gas.ti_end[i] - ti_step_old) : 0ULL;

    // Preserve live fields so this helper is non-destructive
    const double cur_vx = gas.vel_x[i];
    const double cur_vy = gas.vel_y[i];
    const double cur_vz = gas.vel_z[i];
    const double cur_hk1_x = gas.hydro_kick1_dv_x[i];
    const double cur_hk1_y = gas.hydro_kick1_dv_y[i];
    const double cur_hk1_z = gas.hydro_kick1_dv_z[i];
    const double cur_u = gas.u[i];
    const double cur_te = gas.total_energy[i];
    const double cur_ent = gas.entropy[i];
    const double cur_p = gas.pressure[i];

    gas.vel_x[i] = gas.snap_vel_x[i];
    gas.vel_y[i] = gas.snap_vel_y[i];
    gas.vel_z[i] = gas.snap_vel_z[i];
    gas.u[i] = gas.snap_u[i];
    gas.total_energy[i] = gas.snap_total_energy[i];
    const double gm1 = config.gamma - 1.0;
    gas.entropy[i] = (gas.rho[i] > 0.0)
                         ? (gm1 * gas.snap_u[i] / std::pow(gas.rho[i], gm1))
                         : 0.0;

    const double tb = config.timebase_to_float;
    const double t0 = static_cast<double>(ti_start) * tb;
    const double half_dt = 0.5 * static_cast<double>(ti_step_old) * tb;
    const double t1 = t0 + half_dt;

    const double a_start =
        (config.expanding_universe && gas.ti_global_time > ti_start)
            ? Cosmology::get_scale_factor(t0, config)
            : a_curr;

    double drag_factor = 1.0;
    double expansion_factor = 0.0;
    Cosmology::compute_step_factors(t0, t1, config, drag_factor,
                                    expansion_factor);

    KickWork work{};
    auto kin = apply_velocity_kicks(gas, i, half_dt, drag_factor, true);
    work.grav_work = kin.grav_work;

    Thermodynamics::kick_particle_thermodynamics(
        gas, i, kin.ke_spec, kin.prov_ke_spec, kin.grav_work, kin.drag_work,
        half_dt, expansion_factor, a_start, config, true, work);

    gas.vel_x[i] = cur_vx;
    gas.vel_y[i] = cur_vy;
    gas.vel_z[i] = cur_vz;
    gas.hydro_kick1_dv_x[i] = cur_hk1_x;
    gas.hydro_kick1_dv_y[i] = cur_hk1_y;
    gas.hydro_kick1_dv_z[i] = cur_hk1_z;
    gas.u[i] = cur_u;
    gas.total_energy[i] = cur_te;
    gas.entropy[i] = cur_ent;
    gas.pressure[i] = cur_p;

    return work;
}

void Integrator::reapply_wakeup_kick1(GasParticleSystem& gas, size_t i,
                                      uint64_t ti_start, uint64_t ti_step_new,
                                      double a, const Config& config) {
    const double tb = config.timebase_to_float;
    const double t0 = static_cast<double>(ti_start) * tb;
    const double half_dt = 0.5 * static_cast<double>(ti_step_new) * tb;
    const double t1 = t0 + half_dt;

    const double a_start =
        (config.expanding_universe && gas.ti_global_time > ti_start)
            ? Cosmology::get_scale_factor(t0, config)
            : a;

    double drag_factor = 1.0;
    double expansion_factor = 0.0;
    Cosmology::compute_step_factors(t0, t1, config, drag_factor,
                                    expansion_factor);

    KickWork work{};
    auto kin = apply_velocity_kicks(gas, i, half_dt, drag_factor, true);
    work.grav_work = kin.grav_work;

    Thermodynamics::kick_particle_thermodynamics(
        gas, i, kin.ke_spec, kin.prov_ke_spec, kin.grav_work, kin.drag_work,
        half_dt, expansion_factor, a_start, config, true, work);

    gas.budget.gravitational_work += work.grav_work;
    gas.budget.expansion_work += work.exp_work;
    gas.budget.def_switch += work.def_energy;
    gas.budget.entropy_switch += work.entropy_energy;
    gas.budget.floor_injection += work.injected_energy;
}

void Integrator::apply_gas_kick(GasParticleSystem& gas, uint64_t ti_dt,
                                double a, const Config& config, bool is_kick1) {
    const size_t n = gas.num_particles;
    if (n == 0) return;

    double step_grav_work = 0.0;
    double step_exp_work = 0.0;
    double step_def_energy = 0.0;
    double step_entropy_energy = 0.0;
    double step_injected_energy = 0.0;

#pragma omp parallel reduction(+ : step_grav_work, step_exp_work,        \
                                   step_def_energy, step_entropy_energy, \
                                   step_injected_energy)
    {
        uint64_t cached_step = 0;
        uint64_t cached_start = 0;
        double cached_drag = 1.0;
        double cached_exp = 0.0;

#pragma omp for schedule(static)
        for (size_t i = 0; i < n; i++) {
            uint64_t ti_start = 0;
            double half_dt = 0.0, t0 = 0.0, t1 = 0.0;
            if (!get_particle_kick_window(
                    config, gas.ti_global_time, ti_dt, gas.ti_end[i],
                    gas.ti_step[i], is_kick1, ti_start, half_dt, t0, t1)) {
                continue;
            }

            if (is_kick1) {
                gas.snap_vel_x[i] = gas.vel_x[i];
                gas.snap_vel_y[i] = gas.vel_y[i];
                gas.snap_vel_z[i] = gas.vel_z[i];
                gas.snap_u[i] = gas.u[i];
                gas.snap_total_energy[i] = gas.total_energy[i];
            }

            if (gas.ti_step[i] != cached_step || ti_start != cached_start) {
                Cosmology::compute_step_factors(t0, t1, config, cached_drag,
                                                cached_exp);
                cached_step = gas.ti_step[i];
                cached_start = ti_start;
            }
            const double drag_factor = cached_drag;
            const double expansion_factor = cached_exp;

            KickWork work;

            // Kinematics (velocity updates & mechanical work)
            auto kin =
                apply_velocity_kicks(gas, i, half_dt, drag_factor, is_kick1);
            work.grav_work = kin.grav_work;

            // Thermodynamic Update (integration & arbitration)
            Thermodynamics::kick_particle_thermodynamics(
                gas, i, kin.ke_spec, kin.prov_ke_spec, kin.grav_work,
                kin.drag_work, half_dt, expansion_factor, a, config, is_kick1,
                work);

            // Passive scalar (metal) diffusion update
            if (!is_kick1) {
                gas.metal_frac[i] = std::clamp(
                    gas.metal_frac[i] + gas.hydro_dM_Z[i] / gas.mass[i], 0.0,
                    1.0);
                gas.hydro_dM_Z[i] = 0.0;
            }

            // Accumulate local diagnostic work
            step_grav_work += work.grav_work;
            step_exp_work += work.exp_work;
            step_def_energy += work.def_energy;
            step_entropy_energy += work.entropy_energy;
            step_injected_energy += work.injected_energy;
        }
    }

    // Update global diagnostics
    gas.budget.gravitational_work += step_grav_work;
    gas.budget.expansion_work += step_exp_work;
    gas.budget.def_switch += step_def_energy;
    gas.budget.entropy_switch += step_entropy_energy;
    gas.budget.floor_injection += step_injected_energy;
}

void Integrator::compute_forces(SimState& state, const Config& config,
                                Diagnostics& diag, uint64_t ti_dt,
                                bool force_pm) {
    // Update softening
    state.gravity.update_softening(state.scale_factor, config);

    const bool do_pm_step =
        config.use_pm && (force_pm || !config.individual_particle_timesteps ||
                          (config.ti_pm_step > 0 &&
                           (state.ti_total_time % config.ti_pm_step) == 0));

    const bool is_coarse_sync =
        force_pm || do_pm_step || !config.individual_particle_timesteps ||
        (!config.use_pm && state.dm.get_num_active() == state.dm.num_particles);

    // Build gas LBVH every step.
    // Periodically sort DM and stars for cache locality
    {
        ScopedTimer timer(diag, TimerRegion::Tree);
        if (force_pm ||
            (is_coarse_sync && (++spatial_sort_counter % 16 == 0))) {
            state.dm.sort_spatially(config.domain_size);
            state.stars.sort_spatially(config.domain_size);
        }
        state.gas.build_lbvh(config);
    }

    // PM
    {
        ScopedTimer timer(diag, TimerRegion::PM);
        if (config.use_pm && do_pm_step) {
            state.pm.bin_and_assign_mass(state, config);
            state.pm.compute_acceleration(state, config);
            state.pm.interpolate_forces(state, config);
        }
    }

    // Density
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
        HydroSolver::step(state.gas, config, state.scale_factor, ti_dt);
    }

#ifdef GPU_CPU_PARALLEL_EXECUTION
    if (config.use_pp) {
        ScopedTimer timer(diag, TimerRegion::PP);
        pp_worker.wait();
    }
#endif

    // Seed/reset active acc_* and accumulate new PP forces
    if (config.use_pm) {
        ScopedTimer timer(diag, TimerRegion::PM);
        state.gravity.seed_accels_from_pm(state);
    } else {
        state.gravity.reset_accels(state, config);
    }

    if (config.use_pp) {
        ScopedTimer timer(diag, TimerRegion::PP);
#ifndef GPU_CPU_PARALLEL_EXECUTION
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
    apply_collisionless_kick(state.dm.view(), ti_dt, config, is_kick1);
    apply_collisionless_kick(state.stars.view(), ti_dt, config, is_kick1);

    apply_gas_kick(state.gas, ti_dt, state.scale_factor, config, is_kick1);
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
    compute_forces(state, config, diag, ti_dt);

    // KICK 2 (Half step)
    {
        ScopedTimer timer(diag, TimerRegion::KDK);
        apply_kick(state, ti_dt, config, false);
    }

    if (config.enable_cooling) {
        ScopedTimer timer(diag, TimerRegion::Cool);
        state.cooling.apply_cooling(state.gas, config, state.scale_factor);
    }

    if (config.enable_star_formation) {
        ScopedTimer timer(diag, TimerRegion::Stars);
        if (config.enable_sn_feedback || config.enable_stellar_mass_return) {
            state.stellar_feedback.apply_feedback(state.stars, state.gas,
                                                  config, state.total_time,
                                                  state.scale_factor);
        }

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
    spatial_sort_counter = 0;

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
    compute_forces(state, config, dummy_diag, 0, true);

    update_timesteps(state, config);

    state.gas.reset_accumulators();
}
