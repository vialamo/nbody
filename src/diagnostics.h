#pragma once
#include <Eigen/Dense>
#include <array>
#include <chrono>

#include "types.h"

struct Config;
struct EnergyBudget;
struct SimState;
struct TimestepInfo;
class GasParticleSystem;

enum class TimerRegion {
    Step,
    PM,
    PP,
    Hydro,
    Cool,
    Stars,
    Timer,
    Sync,
    KDK,
    IO,
    Tree,
    Density,
    PP_GPU,
    NUM_REGIONS
};
enum class GPUProfRegion { Transf, Ret, Compute, Tree, Dens, NUM_PROF_REGIONS };

class Diagnostics {
   private:
    int cycle = 0;
    uint64_t ti_total_time = 0;
    double sim_time = 0.0;
    double scale_factor = 1.0;
    double softening_length = 0.0;
    double dt_cfl = 0.0, dt_gravity = 0.0, dt_cool = 0.0, dt_final = 0.0;
    uint64_t ti_dt_level;

    double initial_mass = 0.0;
    double total_mass_gas = 0.0;
    double mass_err = 0.0;

    struct SpeciesMetrics {
        double total_mass = 0.0;
        Vec3 total_momentum = {0.0, 0.0, 0.0};
        double ke = 0.0;
        double initial_energy = 0.0;
        bool energy_initialized = false;
        double energy_err = 0.0;
    };
    SpeciesMetrics dm_metrics;
    SpeciesMetrics star_metrics;

    Eigen::Vector3d total_momentum_gas = {0.0, 0.0, 0.0};
    double total_momentum = 0.0;

    double ke_gas = 0.0, pe_total = 0.0, ie_gas = 0.0;
    double total_radiated_energy = 0.0;
    double total_heated_energy = 0.0;
    bool gas_energy_initialized = false;
    double gas_energy_err = 0.0;
    double initial_gas_energy = 0.0;

    double max_gas_density = 0.0, max_gas_pressure = 0.0,
           max_gas_velocity = 0.0;

    size_t particles_at_min_dt = 0;
    size_t non_converged_cooling_particles = 0;
    size_t not_enough_nbg_cases = 0;
    size_t sph_fallback_cases = 0;
    size_t riemann_failed_cases = 0;
    size_t h_non_converged_cases = 0;
    double h_clamp_percent = 0.0;
    double h_inc_percent = 0.0;
    double forced_wakeup_percent = 0.0;
    double ill_cond_percent = 0.0;
    double percent_particles_updated = 0;
    double volume_error = 0.0;

    // Performance State
    int accumulated_cycles = 0;
    std::array<double, static_cast<size_t>(TimerRegion::NUM_REGIONS)>
        accumulated_times{};
    std::array<double, static_cast<size_t>(GPUProfRegion::NUM_PROF_REGIONS)>
        accumulated_prof{};

    void compute_collisionless_metrics(const ConstParticleView& p,
                                       SpeciesMetrics& out);
    double calculate_hydro_energy_error(double current_energy,
                                        const EnergyBudget& budget);
    void compute_gas_metrics(const GasParticleSystem& gas,
                             const Config& config);

    friend class Logger;

   public:
    Diagnostics() = default;
    ~Diagnostics() = default;

    void add_prof_time(GPUProfRegion region, double time_sec);
    void add_time(TimerRegion region, double time_sec);
    void increment_cycle();
    double get_average(TimerRegion region) const;
    double get_prof_average(GPUProfRegion region) const;
    void reset_accumulators();
    double get_average_overhead() const;
    double get_io_time() const;

    void update_physics(const SimState& state, const TimestepInfo& ts,
                        const Config& config);
};

class ScopedTimer {
   private:
    Diagnostics& diag;
    TimerRegion region;
    std::chrono::time_point<std::chrono::high_resolution_clock> start_time;

   public:
    ScopedTimer(Diagnostics& d, TimerRegion r);
    ~ScopedTimer();
};
