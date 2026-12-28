#pragma once

#include <cstdint>

struct Config;
class GasParticleSystem;

namespace HydroSolver {
constexpr double MIN_SIGNAL_VELOCITY = 1e-9;

void step(GasParticleSystem& gas, const Config& config, double a,
          uint64_t ti_dt);

double get_timestep(const GasParticleSystem& gas, const Config& config);

}  // namespace HydroSolver
