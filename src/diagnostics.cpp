#include "diagnostics.h"

#include "gas.h"
#include "state.h"

namespace {
constexpr double MIN_ENERGY_EPS = 1e-12;
}  // namespace

ScopedTimer::ScopedTimer(Diagnostics& d, TimerRegion r) : diag(d), region(r) {
    start_time = std::chrono::high_resolution_clock::now();
}
ScopedTimer::~ScopedTimer() {
    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end_time - start_time;
    diag.add_time(region, elapsed.count());
}

void Diagnostics::add_prof_time(GPUProfRegion region, double time_sec) {
    accumulated_prof[static_cast<size_t>(region)] += time_sec;
}

void Diagnostics::add_time(TimerRegion region, double time_sec) {
    accumulated_times[static_cast<size_t>(region)] += time_sec;
}

void Diagnostics::increment_cycle() {
    cycle++;
    accumulated_cycles++;
}

double Diagnostics::get_average(TimerRegion region) const {
    if (accumulated_cycles == 0) return 0.0;
    return accumulated_times[static_cast<size_t>(region)] / accumulated_cycles;
}

double Diagnostics::get_io_time() const {
    // I/O is usually a single spike, so we just return the accumulated time
    return accumulated_times[static_cast<size_t>(TimerRegion::IO)];
}

double Diagnostics::get_average_overhead() const {
    double total_physics =
        get_average(TimerRegion::PM) + get_average(TimerRegion::PP) +
        get_average(TimerRegion::Hydro) + get_average(TimerRegion::Cool) +
        get_average(TimerRegion::Stars) + get_average(TimerRegion::Timer) +
        get_average(TimerRegion::Sync) + get_average(TimerRegion::KDK) +
        get_average(TimerRegion::Tree) + get_average(TimerRegion::Density);
    return get_average(TimerRegion::Step) - total_physics;
}

double Diagnostics::get_prof_average(GPUProfRegion region) const {
    if (accumulated_cycles == 0) return 0.0;
    return accumulated_prof[static_cast<size_t>(region)] / accumulated_cycles;
}

void Diagnostics::reset_accumulators() {
    accumulated_times.fill(0.0);
    accumulated_prof.fill(0.0);
    accumulated_cycles = 0;
}

void Diagnostics::compute_collisionless_metrics(const ConstParticleView& p,
                                                SpeciesMetrics& out) {
    double sum_mass = 0.0, sum_px = 0.0, sum_py = 0.0, sum_pz = 0.0;
    double k_code = 0.0;

#pragma omp parallel for reduction(+ : sum_mass, sum_px, sum_py, sum_pz, k_code)
    for (size_t i = 0; i < p.num_particles; ++i) {
        double m = p.mass[i];
        double vx = p.vel_x[i];
        double vy = p.vel_y[i];
        double vz = p.vel_z[i];

        sum_mass += m;
        sum_px += m * vx;
        sum_py += m * vy;
        sum_pz += m * vz;
        k_code += 0.5 * m * (vx * vx + vy * vy + vz * vz);
    }

    out.total_mass = sum_mass;
    out.total_momentum = {sum_px, sum_py, sum_pz};
    out.ke = k_code;

    if (!out.energy_initialized) {
        out.initial_energy = k_code;
        out.energy_initialized = true;
    }

    double delta_ke = k_code - out.initial_energy;
    double abs_err = delta_ke - p.budget->gravitational_work +
                     p.budget->expansion_work - p.budget->sf_ke_transfer;

    double denom =
        (out.initial_energy > MIN_ENERGY_EPS) ? out.initial_energy : k_code;

    out.energy_err = (denom > MIN_ENERGY_EPS) ? std::abs(abs_err / denom) : 0.0;
}

double Diagnostics::calculate_hydro_energy_error(double current_energy,
                                                 const EnergyBudget& budget) {
    if (!gas_energy_initialized) {
        initial_gas_energy = current_energy;
        gas_energy_initialized = true;
    }

    double delta_e = current_energy - initial_gas_energy;
    double absolute_error = delta_e - budget.gravitational_work +
                            budget.expansion_work + budget.radiated -
                            budget.photoheated - budget.sf_ke_transfer +
                            budget.sf_thermal_loss - budget.sn_feedback_energy;
    double denominator = std::abs(initial_gas_energy);

    return (denominator > MIN_ENERGY_EPS) ? absolute_error / denominator
                                          : absolute_error;
}

void Diagnostics::compute_gas_metrics(const GasParticleSystem& gas,
                                      const Config& config) {
    double max_rho = 0.0, max_p = 0.0, max_v = 0.0;
    double sum_mass = 0.0, sum_px = 0.0, sum_py = 0.0, sum_pz = 0.0;
    double sum_ke = 0.0, sum_ie = 0.0, total_sim_volume = 0.0;

#pragma omp parallel for reduction(max : max_rho, max_p, max_v)     \
    reduction(+ : sum_mass, sum_px, sum_py, sum_pz, sum_ke, sum_ie, \
                  total_sim_volume)
    for (size_t i = 0; i < gas.num_particles; ++i) {
        max_rho = std::max(max_rho, gas.rho[i]);
        max_p = std::max(max_p, gas.pressure[i]);

        const double vx = gas.vel_x[i] - gas.hydro_kick1_dv_x[i];
        const double vy = gas.vel_y[i] - gas.hydro_kick1_dv_y[i];
        const double vz = gas.vel_z[i] - gas.hydro_kick1_dv_z[i];
        const double v_sq = vx * vx + vy * vy + vz * vz;
        max_v = std::max(max_v, std::sqrt(v_sq));

        const double m = gas.mass[i];
        sum_mass += m;
        sum_px += m * vx;
        sum_py += m * vy;
        sum_pz += m * vz;

        sum_ke += 0.5 * m * v_sq;
        sum_ie += m * gas.u[i];
        total_sim_volume += m / gas.rho[i];
    }

    this->max_gas_density = max_rho;
    this->max_gas_pressure = max_p;
    this->max_gas_velocity = max_v;
    this->total_mass_gas = sum_mass;
    this->total_momentum_gas = {sum_px, sum_py, sum_pz};
    this->ke_gas = sum_ke;
    this->ie_gas = sum_ie;
    this->non_converged_cooling_particles = gas.diag.cooling_failed;

    // Extracted Energy Error
    this->total_radiated_energy = gas.budget.radiated;
    this->total_heated_energy = gas.budget.photoheated;
    this->gas_energy_err =
        calculate_hydro_energy_error(sum_ke + sum_ie, gas.budget);

    // Gas Specific Diagnostics
    const size_t num_gas_particles = gas.num_particles;
    this->particles_at_min_dt = gas.diag.particles_at_min_dt;
    this->h_non_converged_cases = gas.diag.non_converged_h;
    this->sph_fallback_cases = gas.diag.sph_fallback;
    this->riemann_failed_cases = gas.diag.riemann_failed;

    this->percent_particles_updated =
        (config.individual_particle_timesteps &&
         gas.diag.active_particles_num_cycles > 0)
            ? 100.0 * gas.diag.active_particles_fraction /
                  gas.diag.active_particles_num_cycles
            : 100.0;

    double cycle_div = std::max(1, cycle);
    if (num_gas_particles > 0) {
        this->ill_cond_percent =
            100.0 *
            (static_cast<double>(gas.diag.ill_conditioned) / cycle_div) /
            num_gas_particles;
        this->h_clamp_percent =
            100.0 * (static_cast<double>(gas.diag.clamped_h) / cycle_div) /
            num_gas_particles;
        this->h_inc_percent =
            100.0 *
            (static_cast<double>(gas.diag.neighbor_increased) /
             std::max(1, accumulated_cycles)) /
            num_gas_particles;
        this->forced_wakeup_percent =
            100.0 *
            (static_cast<double>(gas.diag.forced_wakeup) /
             std::max(1, accumulated_cycles)) /
            num_gas_particles;
    }

    double box_volume =
        config.domain_size.x * config.domain_size.y * config.domain_size.z;
    this->volume_error = (total_sim_volume / box_volume) - 1.0;
}

void Diagnostics::update_physics(const SimState& state, const TimestepInfo& ts,
                                 const Config& config) {
    // Time and Timestep Metrics
    this->ti_total_time = state.ti_total_time;
    this->sim_time = state.total_time;
    this->scale_factor = state.scale_factor;
    this->dt_cfl = ts.dt_hydro;
    this->dt_gravity = ts.dt_grav;
    this->dt_cool = ts.dt_cool;
    this->dt_final = ts.dt_macro;
    this->softening_length = state.gravity.softening_length;
    this->ti_dt_level =
        TimeConstants::MAX_TIMESTEP_BIN_DEPTH - log2(ts.ti_macro);

    compute_collisionless_metrics(state.dm.const_view(), dm_metrics);
    compute_collisionless_metrics(state.stars.const_view(), star_metrics);
    compute_gas_metrics(state.gas, config);

    // Global System Error Metrics
    double total_momentum_x = dm_metrics.total_momentum.x +
                              star_metrics.total_momentum.x +
                              total_momentum_gas.x();
    double total_momentum_y = dm_metrics.total_momentum.y +
                              star_metrics.total_momentum.y +
                              total_momentum_gas.y();
    double total_momentum_z = dm_metrics.total_momentum.z +
                              star_metrics.total_momentum.z +
                              total_momentum_gas.z();
    this->total_momentum = std::sqrt(total_momentum_x * total_momentum_x +
                                     total_momentum_y * total_momentum_y +
                                     total_momentum_z * total_momentum_z);

    if (initial_mass == 0.0) {
        initial_mass =
            dm_metrics.total_mass + star_metrics.total_mass + total_mass_gas;
    }
    this->mass_err = dm_metrics.total_mass + star_metrics.total_mass +
                     total_mass_gas - initial_mass;
}
