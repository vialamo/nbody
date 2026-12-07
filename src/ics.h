#pragma once
#include "state.h"

namespace Ics {

void initialize_state(SimState& state, Config& config);

struct ZeldovichField {
    std::vector<double> dx;
    std::vector<double> dy;
    std::vector<double> dz;
    double f;
};

ZeldovichField compute_zeldovich_field(double scale_factor,
                                       const Config& config);

}  // namespace Ics
