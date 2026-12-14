#pragma once
#include "state.h"

namespace Ics {

void initialize_state(SimState& state, Config& config);

struct ZeldovichField {
    std::vector<double> dx;
    std::vector<double> dy;
    std::vector<double> dz;
    std::vector<double> vel_dx;
    std::vector<double> vel_dy;
    std::vector<double> vel_dz;
    double f;
    double f2 = 0.0;
};

ZeldovichField compute_zeldovich_field(double scale_factor,
                                       const Config& config);

}  // namespace Ics
