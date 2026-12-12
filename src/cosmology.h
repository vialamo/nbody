#pragma once

struct Config;
struct SimState;

namespace Cosmology {

void update(SimState& state, const Config& config);
double get_time_from_scale_factor(double a, const Config& config);
double get_scale_factor(double t, const Config& config);
void compute_step_factors(double t_start, double t_end, const Config& config,
                          double& drag_factor, double& expansion_factor);
}  // namespace Cosmology
