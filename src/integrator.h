#pragma once

#include <stddef.h>

#include <cstdint>
#ifdef GPU_CPU_PARALLEL_EXECUTION
#include "worker.h"
#endif

struct Config;
struct Diagnostics;
struct KickWork;
struct SimState;
class GasParticleSystem;

class Integrator {
   public:
    void initialize(SimState& state, const Config& config);
    void KDK_step(SimState& state, uint64_t ti_dt, const Config& config,
                  Diagnostics& diag);

    void reapply_wakeup_kick1(GasParticleSystem& gas, size_t i,
                              uint64_t ti_start, uint64_t ti_step_new, double a,
                              const Config& config);
    static KickWork compute_kick1_work_from_snap(GasParticleSystem& gas,
                                                 size_t i, double a_curr,
                                                 const Config& config);

    Integrator() = default;
    ~Integrator() = default;

   private:
    void apply_kick(SimState& state, uint64_t ti_dt, const Config& config,
                    bool is_kick1);
    void apply_gas_kick(GasParticleSystem& gas, uint64_t ti_dt, double a,
                        const Config& config, bool is_kick1);
    void compute_forces(SimState& state, const Config& config,
                        Diagnostics& diag, uint64_t ti_dt = 0,
                        bool force_pm = false);

    uint64_t spatial_sort_counter = 0;

#ifdef GPU_CPU_PARALLEL_EXECUTION
    Worker pp_worker;
#endif
};
