#include "gravity.h"

#include <chrono>
#include <cmath>

#include "diagnostics.h"
#include "kernels.h"
#include "math_utils.h"
#include "state.h"

namespace {
// Floor for squared distances to prevent 1/r singularities
constexpr double MIN_R2_EPSILON = 1e-24;

#ifdef USE_GPU
#pragma omp declare target
#endif
inline double compute_pm_taper(double r, double inv_two_r_s,
                               double taper_coeff) {
    double r_scaled = r * inv_two_r_s;
    return std::erfc(r_scaled) +
           (r * taper_coeff) * std::exp(-r_scaled * r_scaled);
}
#ifdef USE_GPU
#pragma omp end declare target
#endif

double compute_species_timestep(size_t n, const double* ax, const double* ay,
                                const double* az, const double* h,
                                bool use_adaptive, double eps_min,
                                double eps_max, double eta) {
    if (n == 0) return std::numeric_limits<double>::infinity();

    if (!use_adaptive || h == nullptr) {
        double max_a_sq = 1e-18;
#pragma omp parallel for reduction(max : max_a_sq) schedule(static)
        for (size_t i = 0; i < n; ++i) {
            double a_sq = ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i];
            if (a_sq > max_a_sq) max_a_sq = a_sq;
        }
        return std::sqrt((2.0 * eta * eps_min) / std::sqrt(max_a_sq));
    }

    double max_a_over_eps = 1e-9;
#pragma omp parallel for reduction(max : max_a_over_eps) schedule(static)
    for (size_t i = 0; i < n; ++i) {
        double eps_i = h[i];
        if (eps_i < eps_min) eps_i = eps_min;
        if (eps_i > eps_max) eps_i = eps_max;

        double a_mag = std::sqrt(ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i]);
        double ratio = a_mag / eps_i;
        if (ratio > max_a_over_eps) max_a_over_eps = ratio;
    }

    return std::sqrt((2.0 * eta) / max_a_over_eps);
}

}  // namespace

#ifdef USE_GPU
void GravitySolver::resize_gpu_buffers(size_t required_capacity) {
    if (required_capacity > 0 && required_capacity <= current_gpu_capacity) {
        return;
    }

    int dev = omp_get_default_device();

    // Free existing allocations if any
    if (current_gpu_capacity > 0) {
        omp_target_free(d_u_px, dev);
        omp_target_free(d_t_px, dev);
        omp_target_free(d_u_py, dev);
        omp_target_free(d_t_py, dev);
        omp_target_free(d_u_pz, dev);
        omp_target_free(d_t_pz, dev);
        omp_target_free(d_u_m, dev);
        omp_target_free(d_t_m, dev);
        omp_target_free(d_u_ax, dev);
        omp_target_free(d_u_ay, dev);
        omp_target_free(d_u_az, dev);
        omp_target_free(d_u_orig_idx, dev);
        omp_target_free(d_t_orig_idx, dev);
        omp_target_free(d_u_type, dev);
        omp_target_free(d_t_type, dev);
        omp_target_free(d_t_is_active, dev);
        omp_target_free(d_u_morton, dev);
        omp_target_free(d_u_sorted_idx, dev);
        omp_target_free(d_u_eps, dev);
        omp_target_free(d_t_eps, dev);
        omp_target_free(d_u_gradh_fac, dev);
        omp_target_free(d_t_gradh_fac, dev);
        omp_target_free(d_u_xi, dev);
        omp_target_free(d_u_bvh, dev);

        uint8_t* old_is_active = u_is_active.data();
#pragma omp target exit data map( \
        delete : old_is_active[0 : current_gpu_capacity])

        current_gpu_capacity = 0;
        current_bvh_capacity = 0;
    }

    if (required_capacity == 0) return;

    // Allocate new buffers
    u_is_active.resize(required_capacity);
    uint8_t* d_is_act = u_is_active.data();
#pragma omp target enter data map(alloc : d_is_act[0 : required_capacity])

    d_u_px = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_px = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_py = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_py = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_pz = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_pz = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_m = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_m = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_ax = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_ay = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_az = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_orig_idx = (int*)omp_target_alloc(required_capacity * sizeof(int), dev);
    d_t_orig_idx = (int*)omp_target_alloc(required_capacity * sizeof(int), dev);
    d_u_type =
        (uint8_t*)omp_target_alloc(required_capacity * sizeof(uint8_t), dev);
    d_t_type =
        (uint8_t*)omp_target_alloc(required_capacity * sizeof(uint8_t), dev);
    d_t_is_active =
        (uint8_t*)omp_target_alloc(required_capacity * sizeof(uint8_t), dev);
    d_u_morton =
        (uint64_t*)omp_target_alloc(required_capacity * sizeof(uint64_t), dev);
    d_u_sorted_idx =
        (int*)omp_target_alloc(required_capacity * sizeof(int), dev);
    d_u_eps =
        (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_eps =
        (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_gradh_fac =
        (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_t_gradh_fac =
        (double*)omp_target_alloc(required_capacity * sizeof(double), dev);
    d_u_xi = (double*)omp_target_alloc(required_capacity * sizeof(double), dev);

    size_t required_nodes = 2 * required_capacity - 1;
    d_u_bvh = (BVHNode*)omp_target_alloc(required_nodes * sizeof(BVHNode), dev);

    current_gpu_capacity = required_capacity;
    current_bvh_capacity = required_nodes;
}

void GravitySolver::compute_dm_density_and_h(ParticleSystem& dm,
                                             const Config& config) {
    if (!config.use_adaptive_softening_dm || dm.num_particles == 0) return;

    const size_t n_dm = dm.num_particles;
    resize_gpu_buffers(n_dm);

    double *loc_u_px = d_u_px, *loc_u_py = d_u_py, *loc_u_pz = d_u_pz,
           *loc_u_m = d_u_m, *loc_u_h = d_u_eps;
    double *loc_t_px = d_t_px, *loc_t_py = d_t_py, *loc_t_pz = d_t_pz,
           *loc_t_m = d_t_m, *loc_t_h = d_t_eps;
    int *loc_u_orig_idx = d_u_orig_idx, *loc_t_orig_idx = d_t_orig_idx,
        *loc_u_sorted_idx = d_u_sorted_idx;
    BVHNode* loc_bvh = d_u_bvh;

    double* d_dm_px = dm.pos_x.data();
    double* d_dm_py = dm.pos_y.data();
    double* d_dm_pz = dm.pos_z.data();
    double* d_dm_m = dm.mass.data();
    double* d_dm_h = dm.h.data();
    double* d_dm_rho = dm.rho.data();
    double* d_dm_omega = dm.omega.data();

    // Upload DM positions, mass, and previous h guess
#pragma omp target teams distribute parallel for is_device_ptr(         \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx) \
    map(to : d_dm_px[0 : n_dm], d_dm_py[0 : n_dm], d_dm_pz[0 : n_dm],   \
            d_dm_m[0 : n_dm], d_dm_h[0 : n_dm])
    for (size_t i = 0; i < n_dm; ++i) {
        loc_u_px[i] = d_dm_px[i];
        loc_u_py[i] = d_dm_py[i];
        loc_u_pz[i] = d_dm_pz[i];
        loc_u_m[i] = d_dm_m[i];
        loc_u_h[i] = d_dm_h[i];
        loc_u_orig_idx[i] = static_cast<int>(i);
    }

    // Build DM-only Morton order & LBVH
    LBVH::compute_morton_and_sort_indices_gpu(lbvh_ws, n_dm, config.domain_size,
                                              loc_u_px, loc_u_py, loc_u_pz,
                                              d_u_morton, d_u_sorted_idx);

#pragma omp target teams distribute parallel for is_device_ptr(               \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx,       \
            loc_u_sorted_idx, loc_t_px, loc_t_py, loc_t_pz, loc_t_m, loc_t_h, \
            loc_t_orig_idx)
    for (size_t i = 0; i < n_dm; ++i) {
        int idx = loc_u_sorted_idx[i];
        loc_t_px[i] = loc_u_px[idx];
        loc_t_py[i] = loc_u_py[idx];
        loc_t_pz[i] = loc_u_pz[idx];
        loc_t_m[i] = loc_u_m[idx];
        loc_t_h[i] = loc_u_h[idx];
        loc_t_orig_idx[i] = loc_u_orig_idx[idx];
    }

#pragma omp target teams distribute parallel for is_device_ptr(         \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx, \
            loc_t_px, loc_t_py, loc_t_pz, loc_t_m, loc_t_h, loc_t_orig_idx)
    for (size_t i = 0; i < n_dm; ++i) {
        loc_u_px[i] = loc_t_px[i];
        loc_u_py[i] = loc_t_py[i];
        loc_u_pz[i] = loc_t_pz[i];
        loc_u_m[i] = loc_t_m[i];
        loc_u_h[i] = loc_t_h[i];
        loc_u_orig_idx[i] = loc_t_orig_idx[i];
    }

    LBVH::build_topology_and_aggregate_gpu(lbvh_ws, n_dm, loc_u_px, loc_u_py,
                                           loc_u_pz, loc_u_m, d_u_morton,
                                           loc_bvh);

    // GPU Newton-Raphson + Bisection density/h solver
    const Vec3 domain_size = config.domain_size;
    const double target_N = config.target_neighbors;
    const double tol = config.neighbor_tolerance;
    const int max_iter = config.max_iterations;
    const double min_h_cap = config.min_hsml_fraction * softening_length;
    const double max_h_cap = 0.5 * config.domain_size_1d;
    constexpr double sphere_volume_factor = (4.0 / 3.0) * M_PI;

#pragma omp target teams distribute parallel for is_device_ptr(         \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_h, loc_u_orig_idx, \
            loc_bvh)                                                    \
    map(from : d_dm_h[0 : n_dm], d_dm_rho[0 : n_dm], d_dm_omega[0 : n_dm])
    for (size_t i = 0; i < n_dm; ++i) {
        double p1_x = loc_u_px[i], p1_y = loc_u_py[i], p1_z = loc_u_pz[i];
        double h_guess = loc_u_h[i];
        if (h_guess < min_h_cap) h_guess = min_h_cap;
        if (h_guess > max_h_cap) h_guess = max_h_cap;

        double h_low = 0.0;
        double h_high = 1e300;
        double number_density = 0.0;
        double dn_dh = 0.0;

        for (int nr_iter = 0; nr_iter < max_iter; ++nr_iter) {
            number_density = 0.0;
            dn_dh = 0.0;
            double search_sq = h_guess * h_guess;

            LBVH::traverse(
                loc_bvh, loc_u_px, loc_u_py, loc_u_pz, p1_x, p1_y, p1_z,
                search_sq, domain_size,
                [=, &number_density, &dn_dh](int j, double dx, double dy,
                                             double dz, double r2) {
                    if (r2 < search_sq) {
                        double r = std::sqrt(r2);
                        double W, dWdh;
                        Kernels::cubic_spline(r, h_guess, W, dWdh);
                        number_density += W;
                        dn_dh += dWdh;
                    }
                });

            double h3 = h_guess * h_guess * h_guess;
            double effective_neighbors =
                sphere_volume_factor * h3 * number_density;

            if (std::abs(effective_neighbors - target_N) < tol) break;
            if (h_guess <= min_h_cap && effective_neighbors > target_N) break;
            if (h_guess >= max_h_cap && effective_neighbors < target_N) break;

            if (effective_neighbors > target_N)
                h_high = h_guess;
            else
                h_low = h_guess;

            double dN_enc_dh =
                sphere_volume_factor *
                (3.0 * h_guess * h_guess * number_density + h3 * dn_dh);
            double h_new = h_guess;

            if (dN_enc_dh > 0.0) {
                h_new = h_guess - (effective_neighbors - target_N) / dN_enc_dh;
            }

            if (h_new <= h_low || h_new >= h_high || dN_enc_dh <= 0.0) {
                h_new = (h_high > 1e299) ? (1.26 * h_guess)
                                         : std::sqrt(h_low * h_high);
            }

            if (h_new > max_h_cap) h_new = max_h_cap;
            if (h_new < min_h_cap) h_new = min_h_cap;

            if (nr_iter + 1 < max_iter) h_guess = h_new;
        }

        double omega_val =
            (number_density > 0.0)
                ? (1.0 + (h_guess / (3.0 * number_density)) * dn_dh)
                : 1.0;
        if (omega_val < 0.5) omega_val = 0.5;
        if (omega_val > 2.0) omega_val = 2.0;

        int orig = loc_u_orig_idx[i];
        d_dm_h[orig] = h_guess;
        d_dm_rho[orig] = loc_u_m[i] * number_density;
        d_dm_omega[orig] = omega_val;
    }
}

void GravitySolver::upload_species_to_gpu(
    size_t n, size_t offset, uint8_t type, const double* px, const double* py,
    const double* pz, const double* m, const uint8_t* is_active,
    const double* h, const double* rho, const double* omega, bool use_adaptive,
    double eps_min, double eps_max) {
    if (n == 0) return;

    double *loc_u_px = d_u_px, *loc_u_py = d_u_py, *loc_u_pz = d_u_pz,
           *loc_u_m = d_u_m;
    int* loc_u_orig_idx = d_u_orig_idx;
    uint8_t *loc_u_type = d_u_type, *loc_u_is_active = u_is_active.data();
    double *loc_u_eps = d_u_eps, *loc_u_gradh_fac = d_u_gradh_fac;

    if (use_adaptive && h && rho && omega) {
#pragma omp target teams distribute parallel for is_device_ptr(            \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type, \
            loc_u_eps, loc_u_gradh_fac)                                    \
    map(to : px[0 : n], py[0 : n], pz[0 : n], m[0 : n], is_active[0 : n],  \
            h[0 : n], rho[0 : n], omega[0 : n])
        for (size_t i = 0; i < n; ++i) {
            size_t dst = offset + i;
            loc_u_px[dst] = px[i];
            loc_u_py[dst] = py[i];
            loc_u_pz[dst] = pz[i];
            loc_u_m[dst] = m[i];
            loc_u_orig_idx[dst] = static_cast<int>(i);
            loc_u_type[dst] = type;
            loc_u_is_active[dst] = is_active[i];

            double h_i = h[i];
            double eps_val = eps_min;
            double gradh_fac = 0.0;
            if (h_i <= eps_min) {
                eps_val = eps_min;
            } else if (h_i >= eps_max) {
                eps_val = eps_max;
            } else {
                eps_val = h_i;
                gradh_fac = (m[i] * h_i) / (3.0 * rho[i] * omega[i]);
            }
            loc_u_eps[dst] = eps_val;
            loc_u_gradh_fac[dst] = gradh_fac;
        }
    } else {
#pragma omp target teams distribute parallel for is_device_ptr(            \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type, \
            loc_u_eps, loc_u_gradh_fac)                                    \
    map(to : px[0 : n], py[0 : n], pz[0 : n], m[0 : n], is_active[0 : n])
        for (size_t i = 0; i < n; ++i) {
            size_t dst = offset + i;
            loc_u_px[dst] = px[i];
            loc_u_py[dst] = py[i];
            loc_u_pz[dst] = pz[i];
            loc_u_m[dst] = m[i];
            loc_u_orig_idx[dst] = static_cast<int>(i);
            loc_u_type[dst] = type;
            loc_u_is_active[dst] = is_active[i];
            loc_u_eps[dst] = eps_min;
            loc_u_gradh_fac[dst] = 0.0;
        }
    }
}

void GravitySolver::download_species_accels(size_t n, uint8_t type, double* ax,
                                            double* ay, double* az,
                                            const int* d_active_idx,
                                            size_t n_active) {
    if (n == 0) return;

    double *loc_u_ax = d_u_ax, *loc_u_ay = d_u_ay, *loc_u_az = d_u_az;
    int* loc_u_orig_idx = d_u_orig_idx;
    uint8_t* loc_u_type = d_u_type;

#pragma omp target teams distribute parallel for map(tofrom : ax[0 : n],       \
                                                         ay[0 : n], az[0 : n]) \
    is_device_ptr(loc_u_ax, loc_u_ay, loc_u_az, loc_u_orig_idx, loc_u_type)
    for (size_t k = 0; k < n_active; ++k) {
        size_t i = d_active_idx[k];
        if (loc_u_type[i] == type) {
            int orig = loc_u_orig_idx[i];
            ax[orig] += loc_u_ax[i];
            ay[orig] += loc_u_ay[i];
            az[orig] += loc_u_az[i];
        }
    }
}

void GravitySolver::prepare_arrays(ParticleSystem& dm, GasParticleSystem& gas,
                                   StarParticleSystem& stars,
                                   const Config& config, Diagnostics& diag) {
    size_t n_dm = dm.num_particles;
    size_t n_gas = gas.num_particles;
    size_t n_stars = stars.num_particles;
    size_t n_total = n_dm + n_gas + n_stars;

    if (n_total == 0) return;

    auto t_start = std::chrono::high_resolution_clock::now();

    resize_gpu_buffers(n_total);

    // Extract all class members to local stack variables for OpenMP
    double *loc_u_px = d_u_px, *loc_u_py = d_u_py, *loc_u_pz = d_u_pz,
           *loc_u_m = d_u_m;
    double *loc_u_ax = d_u_ax, *loc_u_ay = d_u_ay, *loc_u_az = d_u_az;
    int *loc_u_orig_idx = d_u_orig_idx, *loc_u_sorted_idx = d_u_sorted_idx;
    uint8_t *loc_u_type = d_u_type, *loc_u_is_active = u_is_active.data();

    double *loc_t_px = d_t_px, *loc_t_py = d_t_py, *loc_t_pz = d_t_pz,
           *loc_t_m = d_t_m;
    int* loc_t_orig_idx = d_t_orig_idx;
    uint8_t *loc_t_type = d_t_type, *loc_t_is_active = d_t_is_active;

    double *loc_u_eps = d_u_eps, *loc_t_eps = d_t_eps;
    double *loc_u_gradh_fac = d_u_gradh_fac, *loc_t_gradh_fac = d_t_gradh_fac;

    // Zero out the accelerations on the GPU for the current step
#pragma omp target teams distribute parallel for is_device_ptr( \
        loc_u_ax, loc_u_ay, loc_u_az)
    for (size_t i = 0; i < n_total; ++i) {
        loc_u_ax[i] = 0.0;
        loc_u_ay[i] = 0.0;
        loc_u_az[i] = 0.0;
    }

    const bool use_adaptive_gas = config.use_adaptive_softening_gas;
    const bool use_adaptive_dm = config.use_adaptive_softening_dm;
    const double eps_min = softening_length;
    const double eps_max = config.use_pm
                               ? std::sqrt(config.cutoff_radius_squared)
                               : std::numeric_limits<double>::infinity();

    // On-Device Concatenation
    // Map the CPU particle arrays to the device temporarily to build the
    // unified arrays
    upload_species_to_gpu(n_dm, 0, 0, dm.pos_x.data(), dm.pos_y.data(),
                          dm.pos_z.data(), dm.mass.data(), dm.is_active.data(),
                          dm.h.data(), dm.rho.data(), dm.omega.data(),
                          use_adaptive_dm, eps_min, eps_max);

    upload_species_to_gpu(n_gas, n_dm, 1, gas.pos_x.data(), gas.pos_y.data(),
                          gas.pos_z.data(), gas.mass.data(),
                          gas.is_active.data(), gas.h.data(), gas.rho.data(),
                          gas.omega.data(), use_adaptive_gas, eps_min, eps_max);

    upload_species_to_gpu(n_stars, n_dm + n_gas, 2, stars.pos_x.data(),
                          stars.pos_y.data(), stars.pos_z.data(),
                          stars.mass.data(), stars.is_active.data(), nullptr,
                          nullptr, nullptr, false, eps_min, eps_max);

    auto t_transfer = std::chrono::high_resolution_clock::now();

    // Run Morton generation
    LBVH::compute_morton_and_sort_indices_gpu(
        lbvh_ws, n_total, config.domain_size, loc_u_px, loc_u_py, loc_u_pz,
        d_u_morton, d_u_sorted_idx);

// Permute into temporary device arrays
#pragma omp target teams distribute parallel for is_device_ptr(                \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type,     \
            loc_u_sorted_idx, loc_t_px, loc_t_py, loc_t_pz, loc_t_m,           \
            loc_t_orig_idx, loc_t_type, loc_t_is_active, loc_u_eps, loc_t_eps, \
            loc_u_gradh_fac, loc_t_gradh_fac)
    for (size_t i = 0; i < n_total; ++i) {
        int idx = loc_u_sorted_idx[i];
        loc_t_px[i] = loc_u_px[idx];
        loc_t_py[i] = loc_u_py[idx];
        loc_t_pz[i] = loc_u_pz[idx];
        loc_t_m[i] = loc_u_m[idx];
        loc_t_orig_idx[i] = loc_u_orig_idx[idx];
        loc_t_type[i] = loc_u_type[idx];
        loc_t_is_active[i] = loc_u_is_active[idx];
        loc_t_eps[i] = loc_u_eps[idx];
        loc_t_gradh_fac[i] = loc_u_gradh_fac[idx];
    }

// Copy back to the persistent device arrays
#pragma omp target teams distribute parallel for is_device_ptr(                \
        loc_u_px, loc_u_py, loc_u_pz, loc_u_m, loc_u_orig_idx, loc_u_type,     \
            loc_t_px, loc_t_py, loc_t_pz, loc_t_m, loc_t_orig_idx, loc_t_type, \
            loc_t_is_active, loc_u_eps, loc_t_eps, loc_u_gradh_fac,            \
            loc_t_gradh_fac)
    for (size_t i = 0; i < n_total; ++i) {
        loc_u_px[i] = loc_t_px[i];
        loc_u_py[i] = loc_t_py[i];
        loc_u_pz[i] = loc_t_pz[i];
        loc_u_m[i] = loc_t_m[i];
        loc_u_orig_idx[i] = loc_t_orig_idx[i];
        loc_u_type[i] = loc_t_type[i];
        loc_u_is_active[i] = loc_t_is_active[i];
        loc_u_eps[i] = loc_t_eps[i];
        loc_u_gradh_fac[i] = loc_t_gradh_fac[i];
    }

    // Call the device-side builder
    LBVH::build_topology_and_aggregate_gpu(lbvh_ws, n_total, loc_u_px, loc_u_py,
                                           loc_u_pz, loc_u_m, d_u_morton,
                                           d_u_bvh);

    uint8_t* d_u_is_active_end = u_is_active.data();
#pragma omp target update from(d_u_is_active_end[0 : n_total])

    // Rebuild the dense array sequentially to preserve Morton spatial
    // locality
    u_active_indices.clear();
    for (size_t i = 0; i < n_total; ++i) {
        if (u_is_active[i]) u_active_indices.push_back(i);
    }

    auto t_tree = std::chrono::high_resolution_clock::now();

    // Log the times to diagnostics
    diag.add_prof_time(GPUProfRegion::Transf,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           t_transfer - t_start)
                           .count());
    diag.add_prof_time(GPUProfRegion::Tree,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           t_tree - t_transfer)
                           .count());
}

#else
void GravitySolver::compute_dm_density_and_h(ParticleSystem& dm,
                                             const Config& config) {
    if (!config.use_adaptive_softening_dm || dm.num_particles == 0) return;

    const size_t n_dm = dm.num_particles;
    const Vec3& domain_size = config.domain_size;
    const double target_N = config.target_neighbors;
    const double tol = config.neighbor_tolerance;
    const int max_iter = config.max_iterations;
    const double min_h_cap = config.min_hsml_fraction * softening_length;
    const double max_h_cap = 0.5 * config.domain_size_1d;
    constexpr double sphere_volume_factor = (4.0 / 3.0) * M_PI;

    const double* px = dm.pos_x.data();
    const double* py = dm.pos_y.data();
    const double* pz = dm.pos_z.data();
    const double* mass = dm.mass.data();
    const BVHNode* bvh = dm.bvh_nodes.data();

#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < n_dm; ++i) {
        double p1_x = px[i], p1_y = py[i], p1_z = pz[i];
        double h_guess = dm.h[i];
        if (h_guess < min_h_cap) h_guess = min_h_cap;
        if (h_guess > max_h_cap) h_guess = max_h_cap;

        double h_low = 0.0;
        double h_high = std::numeric_limits<double>::infinity();
        double number_density = 0.0;
        double dn_dh = 0.0;

        for (int nr_iter = 0; nr_iter < max_iter; ++nr_iter) {
            number_density = 0.0;
            dn_dh = 0.0;
            double search_sq = h_guess * h_guess;

            LBVH::traverse(
                bvh, px, py, pz, p1_x, p1_y, p1_z, search_sq, domain_size,
                [=, &number_density, &dn_dh](int j, double dx, double dy,
                                             double dz, double r2) {
                    if (r2 < search_sq) {
                        double r = std::sqrt(r2);
                        double W, dWdh;
                        Kernels::cubic_spline(r, h_guess, W, dWdh);
                        number_density += W;
                        dn_dh += dWdh;
                    }
                });

            double h3 = h_guess * h_guess * h_guess;
            double effective_neighbors =
                sphere_volume_factor * h3 * number_density;

            if (std::abs(effective_neighbors - target_N) < tol) break;
            if (h_guess <= min_h_cap && effective_neighbors > target_N) break;
            if (h_guess >= max_h_cap && effective_neighbors < target_N) break;

            if (effective_neighbors > target_N)
                h_high = h_guess;
            else
                h_low = h_guess;

            double dN_enc_dh =
                sphere_volume_factor *
                (3.0 * h_guess * h_guess * number_density + h3 * dn_dh);
            double h_new = h_guess;

            if (dN_enc_dh > 0.0) {
                h_new = h_guess - (effective_neighbors - target_N) / dN_enc_dh;
            }

            if (h_new <= h_low || h_new >= h_high || dN_enc_dh <= 0.0) {
                h_new = std::isinf(h_high) ? (1.26 * h_guess)
                                           : std::sqrt(h_low * h_high);
            }

            if (h_new > max_h_cap) h_new = max_h_cap;
            if (h_new < min_h_cap) h_new = min_h_cap;

            if (nr_iter + 1 < max_iter) h_guess = h_new;
        }

        double omega_val =
            (number_density > 0.0)
                ? (1.0 + (h_guess / (3.0 * number_density)) * dn_dh)
                : 1.0;
        dm.h[i] = h_guess;
        dm.rho[i] = mass[i] * number_density;
        dm.omega[i] = std::clamp(omega_val, 0.5, 2.0);
    }
}
#endif

// Map accelerations back to native structures
void GravitySolver::map_results(ParticleSystem& dm, GasParticleSystem& gas,
                                StarParticleSystem& stars, Diagnostics& diag) {
#ifdef USE_GPU
    size_t n_active = u_active_indices.size();
    if (n_active == 0) return;

    int* d_active_idx = u_active_indices.data();

    auto start_return = std::chrono::high_resolution_clock::now();
#pragma omp target data map(to : d_active_idx[0 : n_active])
    {
        download_species_accels(dm.num_particles, 0, dm.acc_x.data(),
                                dm.acc_y.data(), dm.acc_z.data(), d_active_idx,
                                n_active);

        download_species_accels(gas.num_particles, 1, gas.acc_x.data(),
                                gas.acc_y.data(), gas.acc_z.data(),
                                d_active_idx, n_active);

        download_species_accels(stars.num_particles, 2, stars.acc_x.data(),
                                stars.acc_y.data(), stars.acc_z.data(),
                                d_active_idx, n_active);
    }

    auto end_return = std::chrono::high_resolution_clock::now();
    diag.add_prof_time(GPUProfRegion::Ret,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           end_return - start_return)
                           .count());
#endif
}

#ifdef USE_GPU
void GravitySolver::add_pp_accel(ParticleSystem& dm, GasParticleSystem& gas,
                                 StarParticleSystem& stars, double a,
                                 const Config& config, Diagnostics& diag) {
    size_t n_dm = dm.num_particles;
    size_t n_gas = gas.num_particles;
    size_t n_stars = stars.num_particles;
    size_t n_total = n_dm + n_gas + n_stars;

    if (n_total == 0) return;

    prepare_arrays(dm, gas, stars, config, diag);

    size_t n_active = u_active_indices.size();
    if (n_active == 0) return;

    // Shared Force Constants
    const Vec3& domain_size = config.domain_size;
    const double G = config.G / (a * a * a);
    const double r_s = config.pm_smoothing_cells * config.cell_size;
    const bool use_pm = config.use_pm;
    const double epsilon = softening_length;
    const double search_sq = use_pm ? config.cutoff_radius_squared
                                    : std::numeric_limits<double>::infinity();
    const double inv_two_r_s = 1.0 / (2.0 * r_s);
    const double taper_coeff = 1.0 / (std::sqrt(M_PI) * r_s);
    const bool use_adaptive =
        config.use_adaptive_softening_gas || config.use_adaptive_softening_dm;

    // Raw pointers for GPU Offload
    int* d_active_idx = u_active_indices.data();
    double* d_px = d_u_px;
    double* d_py = d_u_py;
    double* d_pz = d_u_pz;
    double* d_m = d_u_m;
    double* d_ax = d_u_ax;
    double* d_ay = d_u_ay;
    double* d_az = d_u_az;
    BVHNode* d_bvh = d_u_bvh;
    double* d_eps = d_u_eps;
    double* d_gradh_fac = d_u_gradh_fac;
    double* d_xi = d_u_xi;
    uint8_t* d_type = d_u_type;

    auto start_compute = std::chrono::high_resolution_clock::now();

    if (use_adaptive) {
#pragma omp target teams distribute parallel for is_device_ptr( \
        d_px, d_py, d_pz, d_m, d_eps, d_gradh_fac, d_xi, d_bvh)
        for (size_t i = 0; i < n_total; ++i) {
            double fac = d_gradh_fac[i];
            if (fac == 0.0) {
                d_xi[i] = 0.0;
                continue;
            }

            double p1_x = d_px[i], p1_y = d_py[i], p1_z = d_pz[i];
            double eps_i = d_eps[i];
            double eps_sq = eps_i * eps_i;
            double sum_dphi_dh = 0.0;

            LBVH::traverse(
                d_bvh, d_px, d_py, d_pz, p1_x, p1_y, p1_z, eps_sq, domain_size,
                [=, &sum_dphi_dh](int j, double dx, double dy, double dz,
                                  double r2) {
                    if (r2 > 0.0 && r2 < eps_sq) {
                        double r = std::sqrt(r2 + MIN_R2_EPSILON);
                        double term =
                            d_m[j] * Kernels::gravity_dphi_dh(r, eps_i);
                        if (use_pm) {
                            term *= std::erfc(r * inv_two_r_s);
                        }
                        sum_dphi_dh += term;
                    }
                });

            d_xi[i] = fac * sum_dphi_dh;
        }
    }

#pragma omp target teams distribute parallel for map(                          \
        to : d_active_idx[0 : n_active])                                       \
    is_device_ptr(d_px, d_py, d_pz, d_m, d_eps, d_bvh, d_ax, d_ay, d_az, d_xi, \
                      d_type)
    for (size_t k = 0; k < n_active; ++k) {
        size_t i = d_active_idx[k];

        double p1_x = d_px[i], p1_y = d_py[i], p1_z = d_pz[i];
        double eps_i = d_eps[i];
        double local_acc_x = 0.0, local_acc_y = 0.0, local_acc_z = 0.0;
        double m_i = d_m[i];
        double xi_i = d_xi[i];
        uint8_t type_i = d_type[i];

        LBVH::traverse(
            d_bvh, d_px, d_py, d_pz, p1_x, p1_y, p1_z, search_sq, domain_size,
            [=, &local_acc_x, &local_acc_y, &local_acc_z](
                int j, double dx, double dy, double dz, double r2) {
                if (r2 < search_sq) {
                    double r = std::sqrt(r2 + MIN_R2_EPSILON);
                    double m_j = d_m[j];
                    double eps_j = d_eps[j];

                    double dphi_dr;
                    if (use_adaptive) {
                        dphi_dr =
                            0.5 * (Kernels::gravity_derivatives(r, eps_i) +
                                   Kernels::gravity_derivatives(r, eps_j));
                    } else {
                        dphi_dr = Kernels::gravity_derivatives(r, epsilon);
                    }

                    double force_mag_over_r = G * dphi_dr / r;

                    if (use_pm) {
                        force_mag_over_r *=
                            compute_pm_taper(r, inv_two_r_s, taper_coeff);
                    }

                    local_acc_x += force_mag_over_r * m_j * dx;
                    local_acc_y += force_mag_over_r * m_j * dy;
                    local_acc_z += force_mag_over_r * m_j * dz;

                    // Price & Monaghan (2007) adaptive softening correction
                    // (same species pairs only; dW/dr <= 0 so leading minus
                    // makes it attractive)
                    if (use_adaptive && type_i == d_type[j]) {
                        double xi_j = d_xi[j];
                        if (xi_i != 0.0 || xi_j != 0.0) {
                            double dW_dr_i =
                                (xi_i != 0.0)
                                    ? Kernels::cubic_spline_gradient(r, eps_i)
                                    : 0.0;
                            double dW_dr_j =
                                (xi_j != 0.0)
                                    ? Kernels::cubic_spline_gradient(r, eps_j)
                                    : 0.0;

                            double corr_over_r =
                                -0.5 * (G / m_i) *
                                (m_i * xi_i * dW_dr_i + m_j * xi_j * dW_dr_j) /
                                r;

                            local_acc_x += corr_over_r * dx;
                            local_acc_y += corr_over_r * dy;
                            local_acc_z += corr_over_r * dz;
                        }
                    }
                }
            });
        d_ax[i] += local_acc_x;
        d_ay[i] += local_acc_y;
        d_az[i] += local_acc_z;
    }

    auto end_compute = std::chrono::high_resolution_clock::now();
    diag.add_prof_time(GPUProfRegion::Compute,
                       std::chrono::duration_cast<std::chrono::microseconds>(
                           end_compute - start_compute)
                           .count());
}

#else
namespace {
struct GravitySpeciesView {
    size_t n;
    size_t n_active;
    const double* px;
    const double* py;
    const double* pz;
    const double* mass;
    double* ax;
    double* ay;
    double* az;
    const BVHNode* bvh;
    const int* active_idx;
    const double* h;
    const double* rho;
    const double* omega;
    bool use_adaptive;
    std::vector<double> xi;
};
}  // namespace

void GravitySolver::add_pp_accel(ParticleSystem& dm, GasParticleSystem& gas,
                                 StarParticleSystem& stars, double a,
                                 const Config& config, Diagnostics& diag) {
    if (dm.num_particles == 0 && gas.num_particles == 0 &&
        stars.num_particles == 0) {
        return;
    }

    const Vec3& domain_size = config.domain_size;
    const double G = config.G / (a * a * a);
    const double r_s = config.pm_smoothing_cells * config.cell_size;
    const bool use_pm = config.use_pm;
    const double epsilon = softening_length;
    const double eps_min = softening_length;
    const double eps_max = use_pm ? std::sqrt(config.cutoff_radius_squared)
                                  : std::numeric_limits<double>::infinity();
    const double inv_two_r_s = 1.0 / (2.0 * r_s);
    const double taper_coeff = 1.0 / (std::sqrt(M_PI) * r_s);
    const double search_sq = use_pm ? config.cutoff_radius_squared
                                    : std::numeric_limits<double>::infinity();

    // Register all species in one list (add BHs, etc. here later)
    std::array<GravitySpeciesView, 3> species = {{
        {dm.num_particles,
         dm.get_num_active(),
         dm.pos_x.data(),
         dm.pos_y.data(),
         dm.pos_z.data(),
         dm.mass.data(),
         dm.acc_x.data(),
         dm.acc_y.data(),
         dm.acc_z.data(),
         dm.bvh_nodes.data(),
         dm.active_indices.data(),
         dm.h.data(),
         dm.rho.data(),
         dm.omega.data(),
         config.use_adaptive_softening_dm,
         {}},

        {gas.num_particles,
         gas.get_num_active(),
         gas.pos_x.data(),
         gas.pos_y.data(),
         gas.pos_z.data(),
         gas.mass.data(),
         gas.acc_x.data(),
         gas.acc_y.data(),
         gas.acc_z.data(),
         gas.bvh_nodes.data(),
         gas.active_indices.data(),
         gas.h.data(),
         gas.rho.data(),
         gas.omega.data(),
         config.use_adaptive_softening_gas,
         {}},

        {stars.num_particles,
         stars.get_num_active(),
         stars.pos_x.data(),
         stars.pos_y.data(),
         stars.pos_z.data(),
         stars.mass.data(),
         stars.acc_x.data(),
         stars.acc_y.data(),
         stars.acc_z.data(),
         stars.bvh_nodes.data(),
         stars.active_indices.data(),
         nullptr,
         nullptr,
         nullptr,
         false,
         {}},
    }};

    // PASS 1: Accumulate adaptive softening correction xi_i for adaptive
    // species
    for (auto& target : species) {
        if (!target.use_adaptive || target.n == 0) continue;
        target.xi.assign(target.n, 0.0);

#pragma omp parallel for schedule(dynamic, 64)
        for (size_t i = 0; i < target.n; ++i) {
            double h_i = target.h[i];
            if (h_i <= eps_min || h_i >= eps_max) continue;

            double p1_x = target.px[i], p1_y = target.py[i],
                   p1_z = target.pz[i];
            double eps_sq = h_i * h_i;
            double sum_dphi_dh = 0.0;

            for (const auto& src : species) {
                if (src.n == 0) continue;
                const double* src_m = src.mass;

                LBVH::traverse(
                    src.bvh, src.px, src.py, src.pz, p1_x, p1_y, p1_z, eps_sq,
                    domain_size,
                    [=, &sum_dphi_dh](int j, double dx, double dy, double dz,
                                      double r2) {
                        if (r2 > 0.0 && r2 < eps_sq) {
                            double r = std::sqrt(r2 + MIN_R2_EPSILON);
                            double term =
                                src_m[j] * Kernels::gravity_dphi_dh(r, h_i);
                            if (use_pm) {
                                term *= std::erfc(r * inv_two_r_s);
                            }
                            sum_dphi_dh += term;
                        }
                    });
            }

            double fac = (target.mass[i] * h_i) /
                         (3.0 * target.rho[i] * target.omega[i]);
            target.xi[i] = fac * sum_dphi_dh;
        }
    }

    // PASS 2: Compute gravitational accelerations for all active particles
    for (size_t t_idx = 0; t_idx < species.size(); ++t_idx) {
        auto& target = species[t_idx];
        if (target.n == 0 || target.n_active == 0) continue;

#pragma omp parallel for schedule(dynamic, 64)
        for (size_t k = 0; k < target.n_active; ++k) {
            size_t i = target.active_idx[k];
            double p1_x = target.px[i], p1_y = target.py[i],
                   p1_z = target.pz[i];
            double m_i = target.mass[i];

            double eps_i = epsilon;
            if (target.use_adaptive) {
                eps_i = std::clamp(target.h[i], eps_min, eps_max);
            }
            double xi_i = target.use_adaptive ? target.xi[i] : 0.0;

            double local_acc_x = 0.0, local_acc_y = 0.0, local_acc_z = 0.0;

            for (size_t s_idx = 0; s_idx < species.size(); ++s_idx) {
                const auto& src = species[s_idx];
                if (src.n == 0) continue;

                const bool same_species = (t_idx == s_idx);
                const bool use_sym_eps =
                    (target.use_adaptive || src.use_adaptive);
                const bool apply_gradh_corr =
                    (same_species && target.use_adaptive);
                const double* src_m = src.mass;
                const double* src_h = src.h;
                const double* src_xi =
                    apply_gradh_corr ? src.xi.data() : nullptr;

                LBVH::traverse(
                    src.bvh, src.px, src.py, src.pz, p1_x, p1_y, p1_z,
                    search_sq, domain_size,
                    [=, &local_acc_x, &local_acc_y, &local_acc_z](
                        int j, double dx, double dy, double dz, double r2) {
                        if (r2 > search_sq) return;

                        double r = std::sqrt(r2 + MIN_R2_EPSILON);
                        double m_j = src_m[j];

                        double eps_j = epsilon;
                        if (src.use_adaptive) {
                            eps_j = std::clamp(src_h[j], eps_min, eps_max);
                        }

                        double dphi_dr =
                            use_sym_eps
                                ? 0.5 *
                                      (Kernels::gravity_derivatives(r, eps_i) +
                                       Kernels::gravity_derivatives(r, eps_j))
                                : Kernels::gravity_derivatives(r, epsilon);

                        double force_mag_over_r = G * dphi_dr / r;
                        if (use_pm) {
                            force_mag_over_r *=
                                compute_pm_taper(r, inv_two_r_s, taper_coeff);
                        }

                        local_acc_x += force_mag_over_r * m_j * dx;
                        local_acc_y += force_mag_over_r * m_j * dy;
                        local_acc_z += force_mag_over_r * m_j * dz;

                        if (apply_gradh_corr) {
                            double xi_j = src_xi[j];
                            if (xi_i != 0.0 || xi_j != 0.0) {
                                double dW_dr_i =
                                    (xi_i != 0.0)
                                        ? Kernels::cubic_spline_gradient(r,
                                                                         eps_i)
                                        : 0.0;
                                double dW_dr_j =
                                    (xi_j != 0.0)
                                        ? Kernels::cubic_spline_gradient(r,
                                                                         eps_j)
                                        : 0.0;

                                double corr_over_r = -0.5 * (G / m_i) *
                                                     (m_i * xi_i * dW_dr_i +
                                                      m_j * xi_j * dW_dr_j) /
                                                     r;

                                local_acc_x += corr_over_r * dx;
                                local_acc_y += corr_over_r * dy;
                                local_acc_z += corr_over_r * dz;
                            }
                        }
                    });
            }

            target.ax[i] += local_acc_x;
            target.ay[i] += local_acc_y;
            target.az[i] += local_acc_z;
        }
    }
}
#endif

double GravitySolver::get_timestep(const ParticleSystem& dm,
                                   const GasParticleSystem& gas,
                                   const StarParticleSystem& stars,
                                   const Config& config) const {
    const double eps_min = softening_length;
    const double eps_max = config.use_pm
                               ? std::sqrt(config.cutoff_radius_squared)
                               : std::numeric_limits<double>::infinity();
    const double eta = config.gravity_accuracy_eta;

    double dt_min = compute_species_timestep(
        dm.num_particles, dm.acc_x.data(), dm.acc_y.data(), dm.acc_z.data(),
        dm.h.data(), config.use_adaptive_softening_dm, eps_min, eps_max, eta);

    dt_min = std::min(
        dt_min, compute_species_timestep(
                    gas.num_particles, gas.acc_x.data(), gas.acc_y.data(),
                    gas.acc_z.data(), gas.h.data(),
                    config.use_adaptive_softening_gas, eps_min, eps_max, eta));

    dt_min = std::min(
        dt_min, compute_species_timestep(
                    stars.num_particles, stars.acc_x.data(), stars.acc_y.data(),
                    stars.acc_z.data(), nullptr, false, eps_min, eps_max, eta));

    return dt_min;
}

void GravitySolver::update_softening(double a, const Config& config) {
    double cap_a = config.softening_cap_a;
    double current_comoving_softening = config.base_comoving_softening;

    if (a > cap_a && config.expanding_universe) {
        // Shrink comoving softening so physical softening stays constant
        current_comoving_softening =
            config.base_comoving_softening * (cap_a / a);
    }
    softening_length = current_comoving_softening;
}

void GravitySolver::reset_accels(SimState& state, const Config& config) const {
    std::fill(state.dm.acc_x.begin(), state.dm.acc_x.end(), 0.0);
    std::fill(state.dm.acc_y.begin(), state.dm.acc_y.end(), 0.0);
    std::fill(state.dm.acc_z.begin(), state.dm.acc_z.end(), 0.0);
    std::fill(state.gas.acc_x.begin(), state.gas.acc_x.end(), 0.0);
    std::fill(state.gas.acc_y.begin(), state.gas.acc_y.end(), 0.0);
    std::fill(state.gas.acc_z.begin(), state.gas.acc_z.end(), 0.0);
    std::fill(state.stars.acc_x.begin(), state.stars.acc_x.end(), 0.0);
    std::fill(state.stars.acc_y.begin(), state.stars.acc_y.end(), 0.0);
    std::fill(state.stars.acc_z.begin(), state.stars.acc_z.end(), 0.0);
}

GravitySolver::GravitySolver() {}

GravitySolver::~GravitySolver() {
#ifdef USE_GPU
    resize_gpu_buffers(0);
#endif
}
