#pragma once
#include <random>

struct Config;
class GasParticleSystem;
class StarParticleSystem;

class StarFormation {
   public:
    explicit StarFormation(const Config& config);

    // Evaluates active gas particles and converts eligible ones into stars.
    // Returns the number of stars formed this step
    size_t apply_star_formation(GasParticleSystem& gas,
                                StarParticleSystem& stars, const Config& config,
                                double t, double a, double H,
                                double mean_gas_density_code);

   private:
    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniform_dist{0.0, 1.0};
};
