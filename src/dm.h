#pragma once
#include <vector>

#include "lbvh.h"
#include "particle.h"
#include "types.h"

struct Config;

class DMParticleSystem : public ParticleBase {
   private:
    friend struct ParticleTestAccess;

   public:
    std::vector<double> h;
    std::vector<double> rho;
    std::vector<double> omega;

    DMParticleSystem(const Config& config);

    void sort_spatially(const Vec3& domain_size);

    void add_particle(double px, double py, double pz, double vx, double vy,
                      double vz, double m);

    void update_particle_timesteps(const Config& config,
                                   double softening_length,
                                   double hubble_param);
    void sync_and_activate(uint64_t ti_dt, const Config& config);

   private:
    void sort_arrays(const std::vector<int>& sorted_indices);
};
