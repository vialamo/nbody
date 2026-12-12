#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "lbvh.h"

struct BVHNode;
struct Config;
struct Diagnostics;
struct SimState;
class GasParticleSystem;
class DMParticleSystem;
class StarParticleSystem;

class GravitySolver {
   private:
    size_t current_capacity = 0;
    size_t current_bvh_capacity = 0;

    double *u_px = nullptr, *u_py = nullptr, *u_pz = nullptr, *u_m = nullptr;
    double *t_px = nullptr, *t_py = nullptr, *t_pz = nullptr, *t_m = nullptr;
    double *u_ax = nullptr, *u_ay = nullptr, *u_az = nullptr;
    int *u_orig_idx = nullptr, *t_orig_idx = nullptr, *u_sorted_idx = nullptr;
    uint8_t *u_type = nullptr, *t_type = nullptr, *u_is_active = nullptr,
            *t_is_active = nullptr;
    uint64_t* u_morton = nullptr;
    BVHNode* u_bvh = nullptr;

    // Adaptive softening
    double *u_eps = nullptr, *u_gradh_fac = nullptr;
    double *t_eps = nullptr, *t_gradh_fac = nullptr;
    double* u_xi = nullptr;

    // Arrays requiring CPU interaction
    std::vector<uint8_t> h_is_active;
    std::vector<int> u_active_indices;

    LBVH::Workspace lbvh_ws;

    void prepare_arrays(DMParticleSystem& dm, GasParticleSystem& gas,
                        StarParticleSystem& stars, const Config& config,
                        Diagnostics& diag);

    void resize_buffers(size_t required_capacity);

    void pack_species(size_t n, size_t offset, uint8_t type, const double* px,
                      const double* py, const double* pz, const double* m,
                      const uint8_t* is_active, const double* h,
                      const double* rho, const double* omega, bool use_adaptive,
                      double eps_min, double eps_max);

    void unpack_species_accels(size_t n, uint8_t type, double* ax, double* ay,
                               double* az, const int* active_idx,
                               size_t n_active);

   public:
    GravitySolver();
    ~GravitySolver();

    GravitySolver(const GravitySolver&) = delete;
    GravitySolver& operator=(const GravitySolver&) = delete;

    void compute_dm_density_and_h(DMParticleSystem& dm, const Config& config,
                                  Diagnostics& diag);
    void update_softening(double a, const Config& config);

    void add_pp_accel(DMParticleSystem& dm, GasParticleSystem& gas,
                      StarParticleSystem& stars, double a, const Config& config,
                      Diagnostics& diag);

    void map_results(DMParticleSystem& dm, GasParticleSystem& gas,
                     StarParticleSystem& stars, Diagnostics& diag);

    void reset_accels(SimState& state, const Config& config) const;
    void seed_accels_from_pm(SimState& state) const;

    double get_timestep(const DMParticleSystem& dm,
                        const GasParticleSystem& gas,
                        const StarParticleSystem& stars,
                        const Config& config) const;

    double softening_length = 0.0;
};
