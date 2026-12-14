#pragma once
#include <cstddef>
#include <cstdint>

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
    uint64_t fallback_call_counter = 0;
};
