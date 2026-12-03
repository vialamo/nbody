#pragma once
#include <cstddef>
#include <random>

struct Config;
class GasParticleSystem;
class StarParticleSystem;

// Dalla Vecchia & Schaye (2012)
// Simulating galactic outflows with thermal supernova feedback
// MNRAS 426, 140 (arXiv:1203.5667)
class StellarFeedback {
   public:
    explicit StellarFeedback(const Config& config);

    // Checks for stars reaching sn_delay_myr, explodes them once, and
    // stochastically heats neighboring gas particles by sn_delta_t_k.
    // Returns the number of gas particles heated in this step
    size_t apply_sn_feedback(StarParticleSystem& stars, GasParticleSystem& gas,
                             const Config& config, double t, double a);

   private:
    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniform_dist{0.0, 1.0};
};
