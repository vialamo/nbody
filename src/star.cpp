#include "star.h"

#include <omp.h>

#include <cmath>

#include "config.h"

StarParticleSystem::StarParticleSystem(const Config& config) {}

void StarParticleSystem::add_particle(
    double px, double py, double pz, double vx, double vy, double vz, double ax,
    double ay, double az, double apmx, double apmy, double apmz, double m,
    double mfrac, double t, uint64_t tstep, uint64_t tcurrent, uint64_t tend,
    uint8_t active, uint64_t gas_id) {
    add_base_particle(px, py, pz, vx, vy, vz, m, ax, ay, az, apmx, apmy, apmz,
                      tstep, tcurrent, tend, active);

    birth_time.push_back(t);
    initial_mass.push_back(m);
    metal_frac.push_back(mfrac);
    has_exploded.push_back(0);
    id.push_back(gas_id);
}

void StarParticleSystem::sort_spatially(const Vec3& domain_size) {
    if (compute_morton_order(domain_size)) {
        sort_arrays(sorted_indices);
    }
}

void StarParticleSystem::sort_arrays(const std::vector<int>& sorted_indices) {
    if (num_particles == 0) return;

    sort_base_arrays(sorted_indices);

    // Doubles
    permute_array(birth_time, scratch_double, sorted_indices);
    permute_array(initial_mass, scratch_double, sorted_indices);
    permute_array(metal_frac, scratch_double, sorted_indices);

    // Integers & flags
    permute_array(has_exploded, scratch_uint8, sorted_indices);
    permute_array(id, scratch_uint64, sorted_indices);
}

void StarParticleSystem::sync_and_activate(uint64_t ti_dt,
                                           const Config& config) {
    if (!config.individual_particle_timesteps) {
        ti_global_time += ti_dt;
        active_indices.clear();
        for (size_t i = 0; i < num_particles; ++i) {
            is_active[i] = 1;
            ti_step[i] = ti_dt;
            ti_end[i] = ti_global_time;
            active_indices.push_back(i);
        }
        return;
    }

    uint64_t new_ti_global_time = ti_global_time + ti_dt;

    // Advance global clock
    ti_global_time = new_ti_global_time;

    // Flag active particles
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_particles; ++i) {
        // A particle is active if its block step ends at the new global time
        is_active[i] = (ti_end[i] == ti_global_time) ? 1 : 0;

        // BOOTSTRAP: If it's the very first step (t=0), everyone is active
        if (ti_global_time == ti_dt && ti_end[i] == 0) {
            is_active[i] = 1;
            ti_step[i] = ti_dt;
            ti_end[i] = ti_global_time;
        }
    }

    active_indices.clear();
    for (size_t i = 0; i < num_particles; ++i) {
        if (is_active[i]) {
            active_indices.push_back(i);
        }
    }
}

void StarParticleSystem::update_particle_timesteps(const Config& config,
                                                   double softening_length,
                                                   double hubble_param) {
    if (num_particles == 0) return;

    double dt_max = config.fixed_dt;

    // Apply cosmological expansion limiter
    if (config.expanding_universe && hubble_param > 0.0) {
        dt_max = std::min(dt_max, config.max_expansion_step / hubble_param);
    }

    if (!config.individual_particle_timesteps) {
        // Under global timesteps, calculate the integer step from dt_max
        uint64_t ti_dt =
            static_cast<uint64_t>(dt_max / config.timebase_to_float);
        if (ti_dt == 0) ti_dt = 1;

        for (size_t i = 0; i < num_particles; ++i) {
            ti_step[i] = ti_dt;
            ti_end[i] = ti_global_time + ti_dt;
        }
        return;
    }

    double epsilon = softening_length;

    // Prevent OpenMP from deadlocking on 0-trip dynamic loops
    size_t num_active = get_num_active();
    if (num_active == 0) return;

    const double inv_timebase = 1.0 / config.timebase_to_float;
    const double current_time =
        static_cast<double>(ti_global_time) * config.timebase_to_float;
    const bool limit_sn_horizon = config.enable_sn_feedback &&
                                  config.sn_delay_myr > 0.0 &&
                                  config.unit_time_gyr > 0.0;
    const double t_sn_code =
        limit_sn_horizon
            ? ((config.sn_delay_myr * 1.0e-3) / config.unit_time_gyr)
            : 0.0;
    const double dt_sn_res =
        limit_sn_horizon ? std::max(0.05 * t_sn_code, config.timebase_to_float)
                         : 0.0;
    const uint64_t max_aligned_ti =
        (ti_global_time > 0) ? (ti_global_time & (~ti_global_time + 1))
                             : TimeConstants::TIMEBASE;

#pragma omp parallel for schedule(dynamic, 64)
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = active_indices[k];

        double dt_ideal = dt_max;

        // Gravity Timestep
        double a_mag = std::sqrt(acc_x[i] * acc_x[i] + acc_y[i] * acc_y[i] +
                                 acc_z[i] * acc_z[i]);

        if (a_mag > 0.0) {
            double dt_grav = std::sqrt(
                (2.0 * config.gravity_accuracy_eta * epsilon) / a_mag);
            dt_ideal = std::min(dt_ideal, dt_grav);
        }

        // Keep unexploded stars from sleeping far past sn_delay_myr
        if (limit_sn_horizon && !has_exploded[i]) {
            const double dt_to_sn = (birth_time[i] + t_sn_code) - current_time;
            dt_ideal = std::min(dt_ideal, std::max(dt_to_sn, dt_sn_res));
        }

        // Power-of-two binning
        uint64_t ti_bin;
        if (dt_ideal >= config.fixed_dt) {
            ti_bin = TimeConstants::TIMEBASE;
        } else {
            uint64_t ti_ideal = static_cast<uint64_t>(dt_ideal * inv_timebase);
            // Largest power of 2 <= ti_ideal (clamped to 1)
            ti_bin = (ti_ideal <= 1)
                         ? 1ULL
                         : (1ULL << (63 - __builtin_clzll(ti_ideal)));
        }

        // A particle can only adopt a timestep bin if the current global clock
        // is aligned to an integer multiple of that bin's boundary
        ti_bin = std::min(ti_bin, max_aligned_ti);

        // Update
        ti_step[i] = ti_bin;
        ti_end[i] = ti_global_time + ti_bin;
    }
}
