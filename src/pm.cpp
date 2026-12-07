#include "pm.h"

#include <omp.h>

#include "config.h"
#include "state.h"

namespace {
void bin_and_add_mass(const Config& config, size_t num_particles,
                      const std::vector<double>& pos_x,
                      const std::vector<double>& pos_y,
                      const std::vector<double>& pos_z,
                      const std::vector<double>& mass,
                      std::vector<CIC_Data>& out_cic_data,
                      PM::Grid3D& out_rho_grid) {
    if (num_particles == 0) return;

    out_cic_data.resize(num_particles);

    int Nx = config.mesh_size.x;
    int Ny = config.mesh_size.y;
    int Nz = config.mesh_size.z;
    double inv_cell_size = 1.0 / config.cell_size;
    const size_t stride_x = static_cast<size_t>(Ny) * Nz;
    const size_t stride_y = static_cast<size_t>(Nz);
    const double half_cell = 0.5 * config.cell_size;
    double* rho_data = out_rho_grid.data.data();

// Calculate cells and densities
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_particles; ++i) {
        double px = pos_x[i], py = pos_y[i], pz = pos_z[i];

        // Cell centered PM grid nodes
        double shifted_x = std::fmod(px - half_cell + config.domain_size.x,
                                     config.domain_size.x);
        double shifted_y = std::fmod(py - half_cell + config.domain_size.y,
                                     config.domain_size.y);
        double shifted_z = std::fmod(pz - half_cell + config.domain_size.z,
                                     config.domain_size.z);

        double gx = shifted_x * inv_cell_size;
        double gy = shifted_y * inv_cell_size;
        double gz = shifted_z * inv_cell_size;

        int ix = static_cast<int>(gx);
        int iy = static_cast<int>(gy);
        int iz = static_cast<int>(gz);

        double frac_x = gx - ix;
        double frac_y = gy - iy;
        double frac_z = gz - iz;

        // Trilinear interpolation weights
        double w000 = (1 - frac_x) * (1 - frac_y) * (1 - frac_z);
        double w100 = frac_x * (1 - frac_y) * (1 - frac_z);
        double w010 = (1 - frac_x) * frac_y * (1 - frac_z);
        double w110 = frac_x * frac_y * (1 - frac_z);
        double w001 = (1 - frac_x) * (1 - frac_y) * frac_z;
        double w101 = frac_x * (1 - frac_y) * frac_z;
        double w011 = (1 - frac_x) * frac_y * frac_z;
        double w111 = frac_x * frac_y * frac_z;

        out_cic_data[i] = {ix,   iy,   iz,   w000, w100, w010,
                           w110, w001, w101, w011, w111};

        int ix0 = (ix + Nx) % Nx, ix1 = (ix + 1 + Nx) % Nx;
        int iy0 = (iy + Ny) % Ny, iy1 = (iy + 1 + Ny) % Ny;
        int iz0 = (iz + Nz) % Nz, iz1 = (iz + 1 + Nz) % Nz;

        size_t bx0 = ix0 * stride_x, bx1 = ix1 * stride_x;
        size_t by0 = iy0 * stride_y, by1 = iy1 * stride_y;

        double m = mass[i];
#pragma omp atomic
        rho_data[bx0 + by0 + iz0] += m * w000;
#pragma omp atomic
        rho_data[bx1 + by0 + iz0] += m * w100;
#pragma omp atomic
        rho_data[bx0 + by1 + iz0] += m * w010;
#pragma omp atomic
        rho_data[bx1 + by1 + iz0] += m * w110;
#pragma omp atomic
        rho_data[bx0 + by0 + iz1] += m * w001;
#pragma omp atomic
        rho_data[bx1 + by0 + iz1] += m * w101;
#pragma omp atomic
        rho_data[bx0 + by1 + iz1] += m * w011;
#pragma omp atomic
        rho_data[bx1 + by1 + iz1] += m * w111;
    }
}

void interpolate_forces(const Config& config,
                        const std::vector<int>& active_indices,
                        const std::vector<CIC_Data>& cic_data,
                        const PM::Grid3D& ax_grid, const PM::Grid3D& ay_grid,
                        const PM::Grid3D& az_grid, std::vector<double>& acc_x,
                        std::vector<double>& acc_y,
                        std::vector<double>& acc_z) {
    if (active_indices.empty()) return;

    const size_t num_particles = active_indices.size();
    const int Nx = config.mesh_size.x;
    const int Ny = config.mesh_size.y;
    const int Nz = config.mesh_size.z;

#pragma omp parallel for schedule(static)
    for (size_t k = 0; k < num_particles; ++k) {
        const size_t i = active_indices[k];
        const auto& cd = cic_data[i];

        int ix0 = (cd.ix + Nx) % Nx, ix1 = (cd.ix + 1 + Nx) % Nx;
        int iy0 = (cd.iy + Ny) % Ny, iy1 = (cd.iy + 1 + Ny) % Ny;
        int iz0 = (cd.iz + Nz) % Nz, iz1 = (cd.iz + 1 + Nz) % Nz;

        // Gather force from the 8 intersecting grid nodes
        auto interp = [&](const PM::Grid3D& grid) {
            return grid(ix0, iy0, iz0) * cd.w000 +
                   grid(ix1, iy0, iz0) * cd.w100 +
                   grid(ix0, iy1, iz0) * cd.w010 +
                   grid(ix1, iy1, iz0) * cd.w110 +
                   grid(ix0, iy0, iz1) * cd.w001 +
                   grid(ix1, iy0, iz1) * cd.w101 +
                   grid(ix0, iy1, iz1) * cd.w011 +
                   grid(ix1, iy1, iz1) * cd.w111;
        };

        acc_x[i] = interp(ax_grid);
        acc_y[i] = interp(ay_grid);
        acc_z[i] = interp(az_grid);
    }
}
}  // namespace

PM::Grid3D PM::Grid3D::roll(int shift, int axis) const {
    Grid3D res(Vec3i{nx, ny, nz});

// Collapse flattens the 3 nested loops into 1 for thread distribution
#pragma omp parallel for collapse(3)
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                if (axis == 0) {
                    int new_i = ((i + shift) % nx + nx) % nx;
                    res(new_i, j, k) = (*this)(i, j, k);
                } else if (axis == 1) {
                    int new_j = ((j + shift) % ny + ny) % ny;
                    res(i, new_j, k) = (*this)(i, j, k);
                } else if (axis == 2) {
                    int new_k = ((k + shift) % nz + nz) % nz;
                    res(i, j, new_k) = (*this)(i, j, k);
                }
            }
        }
    }
    return res;
}

PM::PM(const Config& config)
    : rho(config.mesh_size),
      phi(config.mesh_size),
      acc_x(config.mesh_size),
      acc_y(config.mesh_size),
      acc_z(config.mesh_size) {
    acc_x.setZero();
    acc_y.setZero();
    acc_z.setZero();

    if (config.use_pm) {
        int Nx = config.mesh_size.x;
        int Ny = config.mesh_size.y;
        int Nz = config.mesh_size.z;

        // Allocate complex frequency-domain arrays
        size_t complex_size = static_cast<size_t>(Nx) * Ny * (Nz / 2 + 1);
        rho_k.resize(complex_size);
        phi_k.resize(complex_size);

        // Initialize FFTW OpenMP/Thread support
        fftw_init_threads();
        fftw_plan_with_nthreads(omp_get_max_threads());

        fftw_complex* rho_k_fftw =
            reinterpret_cast<fftw_complex*>(rho_k.data());
        fftw_complex* phi_k_fftw =
            reinterpret_cast<fftw_complex*>(phi_k.data());

        // Create the plans and bind them to the grid memory addresses
        forward_plan = fftw_plan_dft_r2c_3d(Nx, Ny, Nz,
                                            const_cast<double*>(rho.raw_data()),
                                            rho_k_fftw, FFTW_ESTIMATE);

        backward_plan = fftw_plan_dft_c2r_3d(
            Nx, Ny, Nz, phi_k_fftw, const_cast<double*>(phi.raw_data()),
            FFTW_ESTIMATE);
    }
}

PM::~PM() {
    if (forward_plan) fftw_destroy_plan(forward_plan);
    if (backward_plan) fftw_destroy_plan(backward_plan);
    fftw_cleanup_threads();
}

void PM::bin_and_assign_mass(SimState& state, const Config& config) {
    rho.setZero();

    DMParticleSystem& dm = state.dm;
    bin_and_add_mass(config, dm.num_particles, dm.pos_x, dm.pos_y, dm.pos_z,
                     dm.mass, dm.cic_data, rho);

    GasParticleSystem& gas = state.gas;
    bin_and_add_mass(config, gas.num_particles, gas.pos_x, gas.pos_y, gas.pos_z,
                     gas.mass, gas.cic_data, rho);

    StarParticleSystem& stars = state.stars;
    bin_and_add_mass(config, stars.num_particles, stars.pos_x, stars.pos_y,
                     stars.pos_z, stars.mass, stars.cic_data, rho);

    rho.data /= config.cell_volume;
}

void PM::interpolate_forces(SimState& state, const Config& config) {
    DMParticleSystem& dm = state.dm;
    ::interpolate_forces(config, dm.active_indices, dm.cic_data, acc_x, acc_y,
                         acc_z, dm.acc_x, dm.acc_y, dm.acc_z);

    GasParticleSystem& gas = state.gas;
    ::interpolate_forces(config, gas.active_indices, gas.cic_data, acc_x, acc_y,
                         acc_z, gas.acc_x, gas.acc_y, gas.acc_z);

    StarParticleSystem& stars = state.stars;
    ::interpolate_forces(config, stars.active_indices, stars.cic_data, acc_x,
                         acc_y, acc_z, stars.acc_x, stars.acc_y, stars.acc_z);
}

void PM::compute_acceleration(SimState& state, const Config& config) {
    int Nx = config.mesh_size.x;
    int Ny = config.mesh_size.y;
    int Nz = config.mesh_size.z;

    // Forward Transform
    fftw_execute(forward_plan);

    const double r_s = config.pm_smoothing_cells * config.cell_size;

    // Compute Frequencies in k-space
#pragma omp parallel for collapse(3)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nz / 2 + 1; ++k) {
                if (i == 0 && j == 0 && k == 0) {
                    phi_k[0] = {0.0, 0.0};
                    continue;
                }

                double kx_freq =
                    static_cast<double>((i < Nx / 2) ? i : (i - Nx));
                double ky_freq =
                    static_cast<double>((j < Ny / 2) ? j : (j - Ny));
                double kz_freq = static_cast<double>(k);

                double kx = kx_freq * 2.0 * M_PI / config.domain_size.x;
                double ky = ky_freq * 2.0 * M_PI / config.domain_size.y;
                double kz = kz_freq * 2.0 * M_PI / config.domain_size.z;
                double k2 = kx * kx + ky * ky + kz * kz;

                size_t idx = static_cast<size_t>(i) * Ny * (Nz / 2 + 1) +
                             static_cast<size_t>(j) * (Nz / 2 + 1) +
                             static_cast<size_t>(k);

                double filter = std::exp(-k2 * r_s * r_s);

                auto sinc = [](double freq_index, int mesh_size) {
                    if (freq_index == 0.0) return 1.0;
                    double arg = M_PI * freq_index / mesh_size;
                    return std::sin(arg) / arg;
                };

                double sinc_x = sinc(kx_freq, Nx);
                double sinc_y = sinc(ky_freq, Ny);
                double sinc_z = sinc(kz_freq, Nz);
                double cic_blur = std::pow(sinc_x * sinc_y * sinc_z, 4);

                phi_k[idx] = rho_k[idx] * (-4.0 * M_PI * config.G / k2) *
                             (filter / cic_blur);
            }
        }
    }

    // Backward Transform
    fftw_execute(backward_plan);

    // Normalization and gradients (4-point central difference)
    double norm = 1.0 / ((double)Nx * Ny * Nz);
    double a_inv3 =
        1.0 / (state.scale_factor * state.scale_factor * state.scale_factor);
    double factor = (-norm / config.cell_size) * a_inv3;

    constexpr double c1 = 2.0 / 3.0;
    constexpr double c2 = 1.0 / 12.0;

#pragma omp parallel for collapse(2)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            int ip1 = (i + 1) % Nx;
            int ip2 = (i + 2) % Nx;
            int im1 = (i - 1 + Nx) % Nx;
            int im2 = (i - 2 + Nx) % Nx;

            int jp1 = (j + 1) % Ny;
            int jp2 = (j + 2) % Ny;
            int jm1 = (j - 1 + Ny) % Ny;
            int jm2 = (j - 2 + Ny) % Ny;

#pragma omp simd
            for (int k = 0; k < Nz; ++k) {
                int kp1 = (k + 1) % Nz;
                int kp2 = (k + 2) % Nz;
                int km1 = (k - 1 + Nz) % Nz;
                int km2 = (k - 2 + Nz) % Nz;

                acc_x(i, j, k) = (c1 * (phi(ip1, j, k) - phi(im1, j, k)) -
                                  c2 * (phi(ip2, j, k) - phi(im2, j, k))) *
                                 factor;
                acc_y(i, j, k) = (c1 * (phi(i, jp1, k) - phi(i, jm1, k)) -
                                  c2 * (phi(i, jp2, k) - phi(i, jm2, k))) *
                                 factor;
                acc_z(i, j, k) = (c1 * (phi(i, j, kp1) - phi(i, j, km1)) -
                                  c2 * (phi(i, j, kp2) - phi(i, j, km2))) *
                                 factor;
            }
        }
    }
}
