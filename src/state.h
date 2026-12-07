#pragma once
#include <memory>

#include "config.h"
#include "cooling.h"
#include "dm.h"
#include "gas.h"
#include "gravity.h"
#include "pm.h"
#include "star.h"
#include "star_formation.h"
#include "stellar_feedback.h"
#include "types.h"

struct SimState {
    uint64_t ti_total_time = 0;
    double total_time = 0.0;
    double scale_factor = 1.0;
    double hubble_param = 0.0;

    DMParticleSystem dm;
    GasParticleSystem gas;
    StarParticleSystem stars;
    Cooling cooling;
    PM pm;
    GravitySolver gravity;
    StarFormation star_formation;
    StellarFeedback stellar_feedback;

    SimState(const Config& config)
        : dm(config),
          gas(config),
          stars(config),
          cooling(config),
          pm(config),
          gravity(),
          star_formation(config),
          stellar_feedback(config) {}

    template <typename Func>
    void for_each_species(Func&& f) {
        f(dm);
        f(gas);
        f(stars);
    }
};
