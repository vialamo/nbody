#include "gas.h"

#include "config.h"
#include "hydro.h"
#include "integrator.h"

GasParticleSystem::GasParticleSystem(const Config& config) {
    reserve_base(config.num_gas_particles);

    hydro_acc_x.reserve(config.num_gas_particles);
    hydro_acc_y.reserve(config.num_gas_particles);
    hydro_acc_z.reserve(config.num_gas_particles);

    h.reserve(config.num_gas_particles);
    rho.reserve(config.num_gas_particles);
    omega.reserve(config.num_gas_particles);
    pressure.reserve(config.num_gas_particles);
    total_energy.reserve(config.num_gas_particles);
    u.reserve(config.num_gas_particles);
    du_dt.reserve(config.num_gas_particles);
    de_dt.reserve(config.num_gas_particles);
    metal_frac.reserve(config.num_gas_particles);
    diff_coeff.reserve(config.num_gas_particles);

    grad_rho.reserve(config.num_gas_particles);
    grad_vx.reserve(config.num_gas_particles);
    grad_vy.reserve(config.num_gas_particles);
    grad_vz.reserve(config.num_gas_particles);
    grad_p.reserve(config.num_gas_particles);
    B_matrix.reserve(config.num_gas_particles);

#ifdef USE_DUAL_METRIC_MFM
    B_face_matrix.reserve(config.num_gas_particles);
    stencil_quality.reserve(config.num_gas_particles);
#endif

    entropy.reserve(config.num_gas_particles);
    max_rel_ke.reserve(config.num_gas_particles);

    vel_x_pred.reserve(config.num_gas_particles);
    vel_y_pred.reserve(config.num_gas_particles);
    vel_z_pred.reserve(config.num_gas_particles);
    pressure_pred.reserve(config.num_gas_particles);

    v_sig_max.reserve(config.num_gas_particles);
    cond_num.reserve(config.num_gas_particles);
    n_enc_final.reserve(config.num_gas_particles);

    changed_timestep.reserve(config.num_gas_particles);
    needs_wakeup.reserve(config.num_gas_particles);

    hydro_dv_x.reserve(config.num_gas_particles);
    hydro_dv_y.reserve(config.num_gas_particles);
    hydro_dv_z.reserve(config.num_gas_particles);
    hydro_du.reserve(config.num_gas_particles);
    hydro_de.reserve(config.num_gas_particles);
    hydro_dM_Z.reserve(config.num_gas_particles);

    snap_vel_x.reserve(config.num_gas_particles);
    snap_vel_y.reserve(config.num_gas_particles);
    snap_vel_z.reserve(config.num_gas_particles);
    snap_u.reserve(config.num_gas_particles);
    snap_total_energy.reserve(config.num_gas_particles);
    snap_pressure.reserve(config.num_gas_particles);
    snap_entropy.reserve(config.num_gas_particles);
    snap_kick1_work.reserve(config.num_gas_particles);

    id.reserve(config.num_gas_particles);
}

void GasParticleSystem::add_particle(double px, double py, double pz, double vx,
                                     double vy, double vz, double m,
                                     double initial_u, double initial_h,
                                     double z_metal) {
    add_base_particle(px, py, pz, vx, vy, vz, m);

    hydro_acc_x.push_back(0.0);
    hydro_acc_y.push_back(0.0);
    hydro_acc_z.push_back(0.0);

    h.push_back(initial_h);
    rho.push_back(0.0);
    omega.push_back(1.0);
    pressure.push_back(0.0);
    u.push_back(initial_u);
    du_dt.push_back(0.0);
    de_dt.push_back(0.0);
    metal_frac.push_back(z_metal);
    diff_coeff.push_back(0.0);
    B_matrix.push_back(Eigen::Matrix3d::Zero());

#ifdef USE_DUAL_METRIC_MFM
    B_face_matrix.push_back(Eigen::Matrix3d::Zero());
    stencil_quality.push_back(0.0);
#endif

    entropy.push_back(0.0);
    max_rel_ke.push_back(0.0);

    vel_x_pred.push_back(vx);
    vel_y_pred.push_back(vy);
    vel_z_pred.push_back(vz);
    pressure_pred.push_back(0.0);

    v_sig_max.push_back(0.0);

    double initial_ke = 0.5 * (vx * vx + vy * vy + vz * vz);
    total_energy.push_back(initial_u + initial_ke);

    grad_rho.push_back(Eigen::Vector3d::Zero());
    grad_vx.push_back(Eigen::Vector3d::Zero());
    grad_vy.push_back(Eigen::Vector3d::Zero());
    grad_vz.push_back(Eigen::Vector3d::Zero());
    grad_p.push_back(Eigen::Vector3d::Zero());

    cond_num.push_back(0);
    n_enc_final.push_back(0);

    changed_timestep.push_back(0);
    needs_wakeup.push_back(0);

    hydro_dv_x.push_back(0.0);
    hydro_dv_y.push_back(0.0);
    hydro_dv_z.push_back(0.0);
    hydro_du.push_back(0.0);
    hydro_de.push_back(0.0);
    hydro_dM_Z.push_back(0.0);

    snap_vel_x.push_back(0.0);
    snap_vel_y.push_back(0.0);
    snap_vel_z.push_back(0.0);
    snap_u.push_back(0.0);
    snap_total_energy.push_back(0.0);
    snap_pressure.push_back(0.0);
    snap_entropy.push_back(0.0);
    snap_kick1_work.push_back({});

    id.push_back(next_id++);
}

void GasParticleSystem::sort_arrays(const std::vector<int>& sorted_indices) {
    if (num_particles == 0) return;

    sort_base_arrays(sorted_indices);

    // Doubles
    permute_array(hydro_acc_x, scratch_double, sorted_indices);
    permute_array(hydro_acc_y, scratch_double, sorted_indices);
    permute_array(hydro_acc_z, scratch_double, sorted_indices);
    permute_array(h, scratch_double, sorted_indices);
    permute_array(rho, scratch_double, sorted_indices);
    permute_array(omega, scratch_double, sorted_indices);
    permute_array(pressure, scratch_double, sorted_indices);
    permute_array(total_energy, scratch_double, sorted_indices);
    permute_array(u, scratch_double, sorted_indices);
    permute_array(du_dt, scratch_double, sorted_indices);
    permute_array(de_dt, scratch_double, sorted_indices);
    permute_array(metal_frac, scratch_double, sorted_indices);
    permute_array(diff_coeff, scratch_double, sorted_indices);

    permute_array(vel_x_pred, scratch_double, sorted_indices);
    permute_array(vel_y_pred, scratch_double, sorted_indices);
    permute_array(vel_z_pred, scratch_double, sorted_indices);
    permute_array(pressure_pred, scratch_double, sorted_indices);

    permute_array(entropy, scratch_double, sorted_indices);
    permute_array(max_rel_ke, scratch_double, sorted_indices);
    permute_array(cond_num, scratch_double, sorted_indices);
    permute_array(n_enc_final, scratch_double, sorted_indices);
    permute_array(v_sig_max, scratch_double, sorted_indices);

    permute_array(hydro_dv_x, scratch_double, sorted_indices);
    permute_array(hydro_dv_y, scratch_double, sorted_indices);
    permute_array(hydro_dv_z, scratch_double, sorted_indices);
    permute_array(hydro_du, scratch_double, sorted_indices);
    permute_array(hydro_de, scratch_double, sorted_indices);
    permute_array(hydro_dM_Z, scratch_double, sorted_indices);

    permute_array(snap_vel_x, scratch_double, sorted_indices);
    permute_array(snap_vel_y, scratch_double, sorted_indices);
    permute_array(snap_vel_z, scratch_double, sorted_indices);
    permute_array(snap_u, scratch_double, sorted_indices);
    permute_array(snap_total_energy, scratch_double, sorted_indices);
    permute_array(snap_pressure, scratch_double, sorted_indices);
    permute_array(snap_entropy, scratch_double, sorted_indices);

    // Eigen types
    permute_array(B_matrix, scratch_mat3, sorted_indices);
    permute_array(grad_rho, scratch_vec3, sorted_indices);
    permute_array(grad_vx, scratch_vec3, sorted_indices);
    permute_array(grad_vy, scratch_vec3, sorted_indices);
    permute_array(grad_vz, scratch_vec3, sorted_indices);
    permute_array(grad_p, scratch_vec3, sorted_indices);

    // Integers & flags
    permute_array(changed_timestep, scratch_uint8, sorted_indices);
    permute_array(needs_wakeup, scratch_uint8, sorted_indices);
    permute_array(id, scratch_uint64, sorted_indices);

    // Other
    permute_array(snap_kick1_work, scratch_kick_work, sorted_indices);

#ifdef USE_DUAL_METRIC_MFM
    permute_array(B_face_matrix, scratch_mat3, sorted_indices);
    permute_array(stencil_quality, scratch_double, sorted_indices);
#endif
}

void GasParticleSystem::build_lbvh(const Config& config) {
    if (num_particles == 0) return;

    // Generate the Morton codes and the index map
    LBVH::compute_morton_and_sort_indices(num_particles, config.domain_size,
                                          pos_x, pos_y, pos_z, morton_codes,
                                          sorted_indices);

    sort_arrays(sorted_indices);

    // Build the tree topology and compute Centers of Mass / Bounding Boxes
    LBVH::build_topology_and_aggregate(num_particles, pos_x, pos_y, pos_z, mass,
                                       &h, morton_codes, bvh_nodes);
}

void GasParticleSystem::sync_and_activate(Integrator& integrator,
                                          uint64_t ti_dt, double a, double H,
                                          const Config& config) {
    if (!config.individual_particle_timesteps) {
        ti_global_time += ti_dt;
        active_indices.clear();
        for (size_t i = 0; i < num_particles; ++i) {
            is_active[i] = 1;
            ti_step[i] = ti_dt;
            ti_end[i] = ti_global_time;
            needs_wakeup[i] = 0;
            active_indices.push_back(i);
        }
        return;
    }

    enforce_timestep_restrictions(ti_dt, config);

    uint64_t new_ti_global_time = ti_global_time + ti_dt;

    // Process wakeups from previous cycle
    for (size_t i = 0; i < num_particles; ++i) {
        if (needs_wakeup[i]) {
            const uint64_t ti_start_old =
                (ti_end[i] >= ti_step[i]) ? (ti_end[i] - ti_step[i]) : 0ULL;
            const uint64_t ti_step_new = new_ti_global_time - ti_start_old;

            // Restore state to ti_start_old and roll back old Kick-1 budget
            vel_x[i] = snap_vel_x[i];
            vel_y[i] = snap_vel_y[i];
            vel_z[i] = snap_vel_z[i];
            u[i] = snap_u[i];
            total_energy[i] = snap_total_energy[i];
            pressure[i] = snap_pressure[i];
            entropy[i] = snap_entropy[i];

            budget.gravitational_work -= snap_kick1_work[i].grav_work;
            budget.expansion_work -= snap_kick1_work[i].exp_work;
            budget.def_switch -= snap_kick1_work[i].def_energy;
            budget.entropy_switch -= snap_kick1_work[i].entropy_energy;
            budget.floor_injection -= snap_kick1_work[i].injected_energy;

            // Shorten step to end at new_ti_global_time while preserving
            // ti_start_old and all accumulated hydro_dv / hydro_du / hydro_de
            ti_step[i] = ti_step_new;
            ti_end[i] = new_ti_global_time;
            changed_timestep[i] = 1;

            integrator.reapply_wakeup_kick1(*this, i, ti_start_old, ti_step_new,
                                            a, config);

            diag.forced_wakeup++;
            needs_wakeup[i] = 0;
        }
    }

    // Advance global clock
    ti_global_time = new_ti_global_time;

    // Flag active particles using
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_particles; ++i) {
        is_active[i] = (ti_end[i] == ti_global_time) ? 1 : 0;

        // BOOTSTRAP: First step assignment
        if (ti_global_time == ti_dt && ti_end[i] == 0) {
            is_active[i] = 1;
            ti_step[i] = ti_dt;
            ti_end[i] = ti_global_time;
            changed_timestep[i] = 1;
        }
    }

    active_indices.clear();
    for (size_t i = 0; i < num_particles; ++i) {
        if (is_active[i]) active_indices.push_back(i);
    }

    diag.active_particles_fraction +=
        num_particles > 0
            ? static_cast<double>(get_num_active()) / num_particles
            : 0;
    diag.active_particles_num_cycles++;
}

void GasParticleSystem::update_particle_timesteps(const Config& config,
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

    size_t num_active = get_num_active();
    if (num_active == 0) return;

    const double inv_timebase = 1.0 / config.timebase_to_float;
    const uint64_t max_aligned_ti =
        (ti_global_time > 0) ? (ti_global_time & (~ti_global_time + 1))
                             : TimeConstants::TIMEBASE;

//#define TIMESTEP_DEBUG_CAP
#ifdef  TIMESTEP_DEBUG_CAP
    uint64_t min_ti_bin = TimeConstants::TIMEBASE;
#pragma omp parallel for schedule(dynamic, 64) reduction(min : min_ti_bin)
#else
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = active_indices[k];

        double dt_ideal = dt_max;

        // Gravity Timestep
        double a_mag = std::sqrt(acc_x[i] * acc_x[i] + acc_y[i] * acc_y[i] +
                                 acc_z[i] * acc_z[i]);
        if (a_mag > 0.0) {
            double eps_i = epsilon;
            if (config.use_adaptive_softening_gas) {
                double eps_max = config.use_pm
                                     ? std::sqrt(config.cutoff_radius_squared)
                                     : std::numeric_limits<double>::infinity();
                eps_i = std::clamp(h[i], softening_length, eps_max);
            }
            double dt_grav =
                std::sqrt((2.0 * config.gravity_accuracy_eta * eps_i) / a_mag);
            dt_ideal = std::min(dt_ideal, dt_grav);
        }

        // CFL Timestep (include post-Kick2 / cooling / feedback sound speed)
        const double c_s_i =
            (rho[i] > 0.0 && pressure[i] > 0.0)
                ? std::sqrt(config.gamma * pressure[i] / rho[i])
                : 0.0;
        const double v_sig = std::max(v_sig_max[i], 2.0 * c_s_i);
        if (v_sig > HydroSolver::MIN_SIGNAL_VELOCITY) {
            double dt_cfl = (h[i] / v_sig) * config.hydro_courant_factor;
            dt_ideal = std::min(dt_ideal, dt_cfl);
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

        // Diagnostic tracker (ti_bin == 1 is identical to n ==
        // MAX_TIMESTEP_BIN_DEPTH)
        if (ti_bin == 1 && ti_global_time > 0) {
#pragma omp atomic
            diag.particles_at_min_dt++;
        }

        // Update
        changed_timestep[i] =
            (changed_timestep[i] || ti_step[i] != ti_bin) ? 1 : 0;
        ti_step[i] = ti_bin;
        ti_end[i] = ti_global_time + ti_bin;
        #ifdef  TIMESTEP_DEBUG_CAP
        min_ti_bin = std::min(min_ti_bin, ti_bin);
        #endif
    }
    
#ifdef  TIMESTEP_DEBUG_CAP
    // Temporary debug cap:
    //   1 -> all gas particles awake every cycle (lockstep power-of-two bins)
    //   2 -> allow at most 1 bin level of sleeping (2x spread)
    //   4 -> allow at most 2 bin levels of sleeping (4x spread), etc.
    constexpr uint64_t DEBUG_MAX_BIN_SPREAD = 16;
    const uint64_t max_allowed_bin =
        (min_ti_bin <= TimeConstants::TIMEBASE / DEBUG_MAX_BIN_SPREAD)
            ? (min_ti_bin * DEBUG_MAX_BIN_SPREAD)
            : TimeConstants::TIMEBASE;
    
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < num_active; ++k) {
        size_t i = active_indices[k];
        uint64_t ti_bin = std::min(ti_step[i], max_allowed_bin);

        if (ti_bin == 1 && ti_global_time > 0) {
#pragma omp atomic
            diag.particles_at_min_dt++;
        }

        changed_timestep[i] =
            (changed_timestep[i] || ti_step[i] != ti_bin) ? 1 : 0;
        ti_step[i] = ti_bin;
        ti_end[i] = ti_global_time + ti_bin;
    }
#endif
}

void GasParticleSystem::enforce_timestep_restrictions(uint64_t ti_dt,
                                                      const Config& config) {
    if (!config.individual_particle_timesteps || ti_dt == 0 ||
        num_particles == 0) {
        return;
    }

    // Reuse ParticleBase scratch buffers to avoid heap allocations per sub-step
    if (scratch_uint64.size() != num_particles) {
        scratch_uint64.resize(num_particles);
    }
    if (scratch_uint8.size() != num_particles) {
        scratch_uint8.resize(num_particles);
    }

    uint64_t* calc_ti_step = scratch_uint64.data();
    uint8_t* was_changed = scratch_uint8.data();

    const uint64_t max_system_ti_step =
        static_cast<uint64_t>(config.fixed_dt / config.timebase_to_float);
    const bool is_bootstrap = (ti_global_time == 0);
    const uint64_t max_aligned = (ti_global_time > 0)
                                     ? (ti_global_time & (~ti_global_time + 1))
                                     : std::numeric_limits<uint64_t>::max();

    // Snapshot ti_step and changed_timestep before traversal
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_particles; ++i) {
        calc_ti_step[i] = ti_step[i];
        if (is_bootstrap) {
            was_changed[i] = 1;
            changed_timestep[i] = 0;
        } else if (changed_timestep[i]) {
            was_changed[i] = 1;
            changed_timestep[i] = 0;
        } else {
            was_changed[i] = 0;
        }
    }

    struct LimitEvent {
        int target_idx;
        uint64_t max_allowed;
    };
    std::vector<LimitEvent> all_events;

    // Read-only LBVH neighbor check
#pragma omp parallel
    {
        std::vector<LimitEvent> local_events;

#pragma omp for schedule(dynamic, 64) nowait
        for (size_t i = 0; i < num_particles; ++i) {
            const uint64_t max_tj_allowed =
                calc_ti_step[i] * TimeConstants::MAX_NGB_TIME_FACTOR;
            if (!was_changed[i] && max_tj_allowed >= max_system_ti_step) {
                continue;
            }

            const double search_sq = h[i] * h[i];
            const double px = pos_x[i];
            const double py = pos_y[i];
            const double pz = pos_z[i];
            uint64_t min_ti_allowed = calc_ti_step[i];

            LBVH::traverse(
                bvh_nodes.data(), pos_x.data(), pos_y.data(), pos_z.data(), px,
                py, pz, search_sq, config.domain_size,
                [&](int j, double /*dx*/, double /*dy*/, double /*dz*/,
                    double r2) {
                    if (j != static_cast<int>(i) &&
                        (r2 < search_sq || r2 < h[j] * h[j])) {
                        if (max_tj_allowed < max_system_ti_step &&
                            calc_ti_step[j] > max_tj_allowed) {
                            local_events.push_back({j, max_tj_allowed});
                        }

                        const uint64_t max_ti_allowed =
                            calc_ti_step[j] *
                            TimeConstants::MAX_NGB_TIME_FACTOR;
                        if (max_ti_allowed < max_system_ti_step &&
                            max_ti_allowed < min_ti_allowed) {
                            min_ti_allowed = max_ti_allowed;
                        }
                    }
                });

            if (min_ti_allowed < calc_ti_step[i]) {
                local_events.push_back({static_cast<int>(i), min_ti_allowed});
            }
        }

        if (!local_events.empty()) {
#pragma omp critical
            {
                all_events.insert(all_events.end(), local_events.begin(),
                                  local_events.end());
            }
        }
    }

    // Commit collected limits
    const uint64_t new_ti_global_time = ti_global_time + ti_dt;
    for (const auto& ev : all_events) {
        const int idx = ev.target_idx;
        const uint64_t ti_start_idx =
            (ti_end[idx] >= ti_step[idx]) ? (ti_end[idx] - ti_step[idx]) : 0ULL;

        if (ti_start_idx == ti_global_time) {
            const uint64_t new_t =
                std::max(ti_dt, std::min(ev.max_allowed, max_aligned));
            if (new_t < ti_step[idx]) {
                changed_timestep[idx] = 1;
                ti_step[idx] = new_t;
                ti_end[idx] = ti_global_time + new_t;
            }
        } else if (ev.max_allowed < ti_step[idx] &&
                   ti_end[idx] > new_ti_global_time) {
            needs_wakeup[idx] = 1;
        }
    }
}

void GasParticleSystem::remove_particles(
    std::vector<size_t>& indices_to_remove) {
    if (indices_to_remove.empty()) return;

    // Sort descending so swapping from the back never invalidates earlier
    // indices
    std::sort(indices_to_remove.rbegin(), indices_to_remove.rend());

    for (size_t idx : indices_to_remove) {
        const size_t n = num_particles;

        remove_base_particle(idx);

        // Hydro & thermodynamics
        swap_and_pop(hydro_acc_x, idx, n);
        swap_and_pop(hydro_acc_y, idx, n);
        swap_and_pop(hydro_acc_z, idx, n);
        swap_and_pop(h, idx, n);
        swap_and_pop(rho, idx, n);
        swap_and_pop(omega, idx, n);
        swap_and_pop(pressure, idx, n);
        swap_and_pop(total_energy, idx, n);
        swap_and_pop(u, idx, n);
        swap_and_pop(du_dt, idx, n);
        swap_and_pop(de_dt, idx, n);
        swap_and_pop(metal_frac, idx, n);
        swap_and_pop(diff_coeff, idx, n);
        swap_and_pop(B_matrix, idx, n);
        swap_and_pop(cond_num, idx, n);
        swap_and_pop(entropy, idx, n);
        swap_and_pop(max_rel_ke, idx, n);

        // Gradients & signal velocity
        swap_and_pop(grad_rho, idx, n);
        swap_and_pop(grad_vx, idx, n);
        swap_and_pop(grad_vy, idx, n);
        swap_and_pop(grad_vz, idx, n);
        swap_and_pop(grad_p, idx, n);
        swap_and_pop(v_sig_max, idx, n);

        // Timeline & wakeup state
        swap_and_pop(changed_timestep, idx, n);
        swap_and_pop(needs_wakeup, idx, n);

        // Predicted & hydro accumulators
        swap_and_pop(vel_x_pred, idx, n);
        swap_and_pop(vel_y_pred, idx, n);
        swap_and_pop(vel_z_pred, idx, n);
        swap_and_pop(pressure_pred, idx, n);
        swap_and_pop(hydro_dv_x, idx, n);
        swap_and_pop(hydro_dv_y, idx, n);
        swap_and_pop(hydro_dv_z, idx, n);
        swap_and_pop(hydro_du, idx, n);
        swap_and_pop(hydro_de, idx, n);
        swap_and_pop(hydro_dM_Z, idx, n);

        // Snapshot backups & debugging
        swap_and_pop(snap_vel_x, idx, n);
        swap_and_pop(snap_vel_y, idx, n);
        swap_and_pop(snap_vel_z, idx, n);
        swap_and_pop(snap_u, idx, n);
        swap_and_pop(snap_total_energy, idx, n);
        swap_and_pop(snap_pressure, idx, n);
        swap_and_pop(snap_entropy, idx, n);
        swap_and_pop(snap_kick1_work, idx, n);
        swap_and_pop(n_enc_final, idx, n);
        swap_and_pop(id, idx, n);

#ifdef USE_DUAL_METRIC_MFM
        swap_and_pop(B_face_matrix, idx, n);
        swap_and_pop(stencil_quality, idx, n);
#endif

        num_particles--;
    }

    // Rebuild active_indices
    active_indices.clear();
    for (size_t i = 0; i < num_particles; ++i) {
        if (is_active[i]) {
            active_indices.push_back(static_cast<int>(i));
        }
    }
}

void GasParticleSystem::reset_accumulators() {
    std::fill(hydro_dv_x.begin(), hydro_dv_x.end(), 0.0);
    std::fill(hydro_dv_y.begin(), hydro_dv_y.end(), 0.0);
    std::fill(hydro_dv_z.begin(), hydro_dv_z.end(), 0.0);
    std::fill(hydro_du.begin(), hydro_du.end(), 0.0);
    std::fill(hydro_de.begin(), hydro_de.end(), 0.0);
    std::fill(hydro_dM_Z.begin(), hydro_dM_Z.end(), 0.0);
}

void GasParticleSystem::reset_diagnostic_counters() {
    diag.active_particles_fraction = 0.0;
    diag.active_particles_num_cycles = 0;
    diag.ill_conditioned = 0;
    diag.clamped_h = 0;
    diag.neighbor_increased = 0;
    diag.forced_wakeup = 0;
}
