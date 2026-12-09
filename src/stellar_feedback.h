#pragma once
#include <cstddef>
#include <random>

struct Config;
class GasParticleSystem;
class StarParticleSystem;

// Continuous SSP Mass Return (Leitner & Kravtsov 2011) &
// Stochastic Thermal SNII Feedback (Dalla Vecchia & Schaye 2012)
// MNRAS 426, 140 (arXiv:1203.5667)
class StellarFeedback {
   public:
    explicit StellarFeedback(const Config& config);

    // Evaluates continuous stellar mass/metal return and prompt SNII thermal
    // feedback in a single shared LBVH neighbor pass.
    // Returns the number of gas particles thermally heated by SNII in this step
    size_t apply_feedback(StarParticleSystem& stars, GasParticleSystem& gas,
                          const Config& config, double t, double a);

   private:
    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniform_dist{0.0, 1.0};
};
