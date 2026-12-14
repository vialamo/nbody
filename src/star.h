#pragma once
#include <vector>

#include "lbvh.h"
#include "particle.h"
#include "types.h"

struct Config;

class StarParticleSystem : public ParticleBase {
   public:
    std::vector<double> birth_time;
    std::vector<double> initial_mass;
    std::vector<double> metal_frac;
    std::vector<uint8_t> has_exploded;
    std::vector<uint64_t> id;

    StarParticleSystem(const Config& config);

    void sort_spatially(const Vec3& domain_size);

    void add_particle(double px, double py, double pz, double vx, double vy,
                      double vz, double ax, double ay, double az, double apmx,
                      double apmy, double apmz, double m, double metal_frac,
                      double t, uint64_t ti_step, uint64_t ti_current,
                      uint64_t ti_end, uint8_t active, uint64_t gas_id);

    void update_particle_timesteps(const Config& config,
                                   double softening_length,
                                   double hubble_param);
    void sync_and_activate(uint64_t ti_dt, const Config& config);

   private:
    void sort_arrays(const std::vector<int>& sorted_indices);
};
