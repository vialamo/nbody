#include "cooling.h"

#include <H5Cpp.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

#include "config.h"
#include "constants.h"
#include "gas.h"
#include "thermodynamics.h"

namespace {
std::vector<double> read_hdf5_dataset_3d(const H5::H5File& file,
                                         const std::string& dataset_name,
                                         size_t expected_nd, size_t expected_nz,
                                         size_t expected_nt) {
    H5::DataSet dataset = file.openDataSet(dataset_name);
    H5::DataSpace dataspace = dataset.getSpace();

    int rank = dataspace.getSimpleExtentNdims();
    if (rank != 3) {
        throw std::runtime_error("Dataset '" + dataset_name +
                                 "' must be 3D, got rank " +
                                 std::to_string(rank));
    }

    hsize_t dims[3];
    dataspace.getSimpleExtentDims(dims, nullptr);

    if (dims[0] != expected_nd || dims[1] != expected_nz ||
        dims[2] != expected_nt) {
        throw std::runtime_error(
            "Dimension mismatch in '" + dataset_name + "': expected [" +
            std::to_string(expected_nd) + ", " + std::to_string(expected_nz) +
            ", " + std::to_string(expected_nt) + "] but got [" +
            std::to_string(dims[0]) + ", " + std::to_string(dims[1]) + ", " +
            std::to_string(dims[2]) + "]");
    }

    hsize_t num_elements = dims[0] * dims[1] * dims[2];
    std::vector<double> data(num_elements);

    dataset.read(data.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace::ALL,
                 H5::DataSpace::ALL);
    return data;
}

// Helper function to read a 1D HDF5 Attribute attached to a dataset
std::vector<double> read_hdf5_attribute(const H5::H5File& file,
                                        const std::string& dataset_name,
                                        const std::string& attr_name) {
    H5::DataSet dataset = file.openDataSet(dataset_name);
    H5::Attribute attr = dataset.openAttribute(attr_name);
    H5::DataSpace dataspace = attr.getSpace();

    hsize_t num_elements = dataspace.getSimpleExtentNpoints();
    std::vector<double> data(num_elements);

    attr.read(H5::PredType::NATIVE_DOUBLE, data.data());
    return data;
}
}  // namespace

void Cooling::load_cooling_tables(const Config& config) {
    if (config.cooling_table_path.empty() || !config.enable_cooling) {
        table_loaded = false;
        return;
    }

    try {
        H5::H5File file(config.cooling_table_path, H5F_ACC_RDONLY);

        std::string base_path = "/CoolingRates/Metals/";

        // Read the 1D axes from the Attributes of the Cooling dataset
        cooling_data.density =
            read_hdf5_attribute(file, base_path + "Cooling", "Parameter1");
        cooling_data.redshift =
            read_hdf5_attribute(file, base_path + "Cooling", "Parameter2");
        cooling_data.temperature =
            read_hdf5_attribute(file, base_path + "Cooling", "Temperature");

        for (double& t : cooling_data.temperature) {
            t = std::log10(t);
        }

        // Store the dimensions
        cooling_data.Nz = cooling_data.redshift.size();
        cooling_data.Nd = cooling_data.density.size();
        cooling_data.Nt = cooling_data.temperature.size();

        /// Read and validate the 3D data tables [Nd, Nz, Nt]
        cooling_data.cooling_metal =
            read_hdf5_dataset_3d(file, base_path + "Cooling", cooling_data.Nd,
                                 cooling_data.Nz, cooling_data.Nt);
        cooling_data.heating_metal =
            read_hdf5_dataset_3d(file, base_path + "Heating", cooling_data.Nd,
                                 cooling_data.Nz, cooling_data.Nt);

        cooling_data.cooling_primordial = read_hdf5_dataset_3d(
            file, "/CoolingRates/Primordial/Cooling", cooling_data.Nd,
            cooling_data.Nz, cooling_data.Nt);
        cooling_data.heating_primordial = read_hdf5_dataset_3d(
            file, "/CoolingRates/Primordial/Heating", cooling_data.Nd,
            cooling_data.Nz, cooling_data.Nt);

        // Ensure the arrays size match the product of the axes
        size_t expected_size =
            cooling_data.Nz * cooling_data.Nd * cooling_data.Nt;
        if (cooling_data.cooling_metal.size() != expected_size) {
            throw std::runtime_error(
                "Table size mismatch! Expected " +
                std::to_string(expected_size) + " but got " +
                std::to_string(cooling_data.cooling_metal.size()));
        }

        // Precalculate cgs to code unit conversions
        double X_over_mp = Constants::X_MASS_FRAC / Constants::M_P_CGS;

        // Both Cooling and Heating scale with (rho_code / a^5) because both are
        // normalized by nH^2
        double cooling_factor = config.unit_density_cgs *
                                (X_over_mp * X_over_mp) *
                                config.cooling_conversion_factor;

        size_t stride_d = cooling_data.Nz * cooling_data.Nt;

        for (size_t id = 0; id < cooling_data.Nd; ++id) {
            for (size_t iz = 0; iz < cooling_data.Nz; ++iz) {
                for (size_t it = 0; it < cooling_data.Nt; ++it) {
                    size_t idx = id * stride_d + iz * cooling_data.Nt + it;

                    cooling_data.heating_primordial[idx] *= cooling_factor;
                    cooling_data.heating_metal[idx] *= cooling_factor;

                    cooling_data.cooling_primordial[idx] *= cooling_factor;
                    cooling_data.cooling_metal[idx] *= cooling_factor;
                }
            }
        }

        file.close();
        table_loaded = true;
        std::cout << "Successfully loaded HM2012 cooling tables: "
                  << config.cooling_table_path << std::endl;
        std::cout << "Grid Dimensions [z, rho, T]: [" << cooling_data.Nz << ", "
                  << cooling_data.Nd << ", " << cooling_data.Nt << "]\n"
                  << std::endl;

    } catch (const H5::Exception& e) {
        std::cerr << "HDF5 Error loading cooling tables: " << e.getDetailMsg()
                  << std::endl;
        table_loaded = false;
    } catch (const std::exception& e) {
        std::cerr << "Error loading cooling tables: " << e.what() << std::endl;
        table_loaded = false;
    }
}

Cooling::Cooling(const Config& config) { load_cooling_tables(config); }

inline int Cooling::get_index(double value,
                              const std::vector<double>& axis) const {
    if (value <= axis.front()) return 0;
    if (value >= axis.back()) return axis.size() - 2;

    auto it = std::upper_bound(axis.begin(), axis.end(), value);
    return std::max(0, static_cast<int>(std::distance(axis.begin(), it)) - 1);
}

double Cooling::trilinear_interpolate(const std::vector<double>& data, double z,
                                      double log_nH, double log_T) const {
    // Get the lower-bound indices
    int iz = get_index(z, cooling_data.redshift);
    int id = get_index(log_nH, cooling_data.density);
    int it = get_index(log_T, cooling_data.temperature);

    // Ensure indices never reach the last element, so index + 1 is safe
    iz = std::max(0, std::min(iz, static_cast<int>(cooling_data.Nz - 2)));
    id = std::max(0, std::min(id, static_cast<int>(cooling_data.Nd - 2)));
    it = std::max(0, std::min(it, static_cast<int>(cooling_data.Nt - 2)));

    // Calculate the fractional distances (weights) between 0.0 and 1.0 along
    // each axis
    double wz = (z - cooling_data.redshift[iz]) /
                (cooling_data.redshift[iz + 1] - cooling_data.redshift[iz]);
    double wd = (log_nH - cooling_data.density[id]) /
                (cooling_data.density[id + 1] - cooling_data.density[id]);
    double wt =
        (log_T - cooling_data.temperature[it]) /
        (cooling_data.temperature[it + 1] - cooling_data.temperature[it]);

    // Clamp the weights to [0.0, 1.0] in case the input was outside
    // the table limits
    wz = std::max(0.0, std::min(1.0, wz));
    wd = std::max(0.0, std::min(1.0, wd));
    wt = std::max(0.0, std::min(1.0, wt));

    // Compute the 1D array indices for the 8 corners of the 3D box
    // HDF5 Row-Major Stride for [Nd, Nz, Nt]:
    // index = d * (Nz * Nt) + z * Nt + t
    size_t stride_d = cooling_data.Nz * cooling_data.Nt;
    size_t stride_z = cooling_data.Nt;

    size_t c000 = (id)*stride_d + (iz)*stride_z + (it);
    size_t c001 = (id)*stride_d + (iz)*stride_z + (it + 1);
    size_t c010 = (id)*stride_d + (iz + 1) * stride_z + (it);
    size_t c011 = (id)*stride_d + (iz + 1) * stride_z + (it + 1);
    size_t c100 = (id + 1) * stride_d + (iz)*stride_z + (it);
    size_t c101 = (id + 1) * stride_d + (iz)*stride_z + (it + 1);
    size_t c110 = (id + 1) * stride_d + (iz + 1) * stride_z + (it);
    size_t c111 = (id + 1) * stride_d + (iz + 1) * stride_z + (it + 1);

    // Interpolate along the Temperature axis (t) first
    double c00 = data[c000] * (1.0 - wt) + data[c001] * wt;  // id, iz
    double c01 = data[c010] * (1.0 - wt) + data[c011] * wt;  // id, iz+1
    double c10 = data[c100] * (1.0 - wt) + data[c101] * wt;  // id+1, iz
    double c11 = data[c110] * (1.0 - wt) + data[c111] * wt;  // id+1, iz+1

    // Interpolate along the Redshift axis (z)
    double c0 = c00 * (1.0 - wz) + c01 * wz;  // id
    double c1 = c10 * (1.0 - wz) + c11 * wz;  // id+1

    // Interpolate along the Density axis (d)
    double interpolated_value = c0 * (1.0 - wd) + c1 * wd;

    return interpolated_value;
}

double Cooling::compute_du_dt(double u_code, double rho_code, double Z,
                              double a, const Config& config) const {
    if (!table_loaded) return 0.0;

    // Values for the axes
    double T_kelvin =
        Thermodynamics::get_temp_from_internal_energy(u_code, a, config);
    double log_T = std::log10(T_kelvin);

    double rho_cgs = (rho_code * config.unit_density_cgs) / (a * a * a);
    double nH_cgs = (rho_cgs * Constants::X_MASS_FRAC) / Constants::M_P_CGS;
    double log_nH = std::log10(nH_cgs);

    double z = 1.0 / a - 1.0;

    // Interpolate the pre-converted rates
    double lambda_metal =
        trilinear_interpolate(cooling_data.cooling_metal, z, log_nH, log_T);
    double gamma_metal =
        trilinear_interpolate(cooling_data.heating_metal, z, log_nH, log_T);

    double lambda_prim = trilinear_interpolate(cooling_data.cooling_primordial,
                                               z, log_nH, log_T);
    double gamma_prim = trilinear_interpolate(cooling_data.heating_primordial,
                                              z, log_nH, log_T);

    // Combine rates based on metallicity
    double metal_ratio = Z / Constants::Z_SOLAR;

    double lambda_scaled = lambda_prim + (lambda_metal * metal_ratio);
    double gamma_scaled = gamma_prim + (gamma_metal * metal_ratio);

    // Apply dynamic scale factor and density dependencies
    // The a^5 denominator breaks down into a^3 (to convert rho_code to
    // rho_phys) and a^2 (to convert du_phys/dt to du_code/dt)
    double a2 = a * a;
    double a5 = a2 * a2 * a;

    double heating_code = (gamma_scaled * rho_code) / a5;
    double cooling_code = (lambda_scaled * rho_code) / a5;

    // Return the final volumetric code energy change
    return heating_code - cooling_code;
}

double Cooling::solve_cooling_implicit(double u_old, double rho_code, double Z,
                                       double a, double dt, double u_floor,
                                       const Config& config,
                                       int& iterations_taken) const {
    iterations_taken = 0;
    double du_dt_initial = compute_du_dt(u_old, rho_code, Z, a, config);
    if (du_dt_initial == 0.0) {
        return std::max(u_old, u_floor);
    }

    double u_low, u_high;

    // Negative means cooling, positive means heating
    if (du_dt_initial < 0.0) {
        if (u_old <= u_floor) {
            return u_floor;
        }

        // Search downward from u_old to isolate the physical root connected
        // to u_old without jumping across the 10^4 - 10^5 K cooling peak
        u_high = u_old;
        bool bracket_found = false;

        // Fast local probe near the explicit Euler target when dt << t_cool
        const double du_exp = -dt * du_dt_initial;  // > 0
        if (du_exp < 0.2 * u_old) {
            const double u_probe = std::max(u_floor, u_old - 2.0 * du_exp);
            const double f_probe =
                u_probe - u_old -
                dt * compute_du_dt(u_probe, rho_code, Z, a, config);
            if (f_probe <= 0.0) {
                u_low = u_probe;
                bracket_found = true;
            } else if (u_probe <= u_floor) {
                return u_floor;
            } else {
                u_high = u_probe;
            }
        }

        // Step downward in ~0.125 dex increments (finer than the cooling peak)
        // to verify rapid cooling all the way to u_floor or catch the hot root
        constexpr double STEP_FACTOR = 0.75;
        while (!bracket_found) {
            const double u_try = std::max(u_floor, u_high * STEP_FACTOR);
            const double f_try =
                u_try - u_old -
                dt * compute_du_dt(u_try, rho_code, Z, a, config);

            if (f_try <= 0.0) {
                u_low = u_try;
                bracket_found = true;
                break;
            }

            if (u_try <= u_floor) {
                // f(u) > 0 across the entire path from u_old down to u_floor:
                // cooling genuinely depleted thermal energy to the floor
                return u_floor;
            }

            u_high = u_try;
        }
    } else {
        // Heating: u_new must be greater than u_old
        u_low = u_old;
        u_high = std::max(u_old * 2.0, u_floor);

        // Find an upper bracket using standard derivative signs
        while ((u_high - u_old -
                dt * compute_du_dt(u_high, rho_code, Z, a, config)) < 0.0) {
            u_high *= 2.0;
            if (u_high > 1e6 * std::max(u_old, u_floor))
                break;  // Safety escape
        }

        // Explicit fallback if the safety escape triggers
        if ((u_high - u_old -
             dt * compute_du_dt(u_high, rho_code, Z, a, config)) < 0.0) {
            iterations_taken = 1;
            return std::max(u_old + (dt * du_dt_initial), u_floor);
        }
    }

    constexpr double TOLERANCE = 1e-5;
    double u_guess = u_old;
    int iter = 0;

    // Bisection loop
    for (; iter < MAX_ITER; ++iter) {
        u_guess = 0.5 * (u_low + u_high);
        double f_guess = u_guess - u_old -
                         dt * compute_du_dt(u_guess, rho_code, Z, a, config);

        if (std::abs(u_high - u_low) / u_guess < TOLERANCE) {
            break;
        }

        if (f_guess > 0.0) {
            u_high = u_guess;  // Guess was too high
        } else {
            u_low = u_guess;  // Guess was too low
        }
    }

    iterations_taken = iter;
    return std::max(u_guess, u_floor);
}

void Cooling::apply_cooling(GasParticleSystem& gas, const Config& config,
                            double a) {
    if (!config.enable_cooling) return;

    double u_floor = Thermodynamics::get_u_floor(a, config);

    double total_radiated = 0.0;
    double total_photoheated = 0.0;
    size_t non_converged_count = 0;

    double gamma_minus_1 = config.gamma - 1.0;

    const double timebase_to_float = config.timebase_to_float;

    size_t num_active = gas.get_num_active();
    if (num_active != 0) {
#pragma omp parallel for schedule(static) \
    reduction(+ : total_radiated, total_photoheated, non_converged_count)
        for (size_t k = 0; k < num_active; ++k) {
            size_t i = gas.active_indices[k];

            double local_rho = gas.rho[i];
            if (local_rho > config.density_floor) {  // Skip vacuum particles
                double local_Z_frac = gas.metal_frac[i];
                double u_initial = gas.u[i];
                double dt_particle = gas.ti_step[i] * timebase_to_float;
                double u_eff_floor = std::max(
                    u_floor,
                    Thermodynamics::get_eos_u_code(local_rho, a, config));

                int iters = 0;
                // Solve cooling implicitly across the full macro-step
                double u_current = solve_cooling_implicit(
                    u_initial, local_rho, local_Z_frac, a, dt_particle,
                    u_eff_floor, config, iters);

                if (iters >= Cooling::MAX_ITER) {
                    non_converged_count++;
                }

                double delta_u = u_current - u_initial;
                if (std::abs(delta_u) > 0.0) {
                    gas.u[i] += delta_u;
                    gas.total_energy[i] += delta_u;
                    gas.entropy[i] = gamma_minus_1 * gas.u[i] /
                                     std::pow(gas.rho[i], gamma_minus_1);
                    // Keep pressure synced for post-cooling CFL and I/O
                    gas.pressure[i] = gamma_minus_1 * local_rho * gas.u[i];

                    double delta_E = delta_u * gas.mass[i];
                    if (delta_u < 0.0) {
                        total_radiated -= delta_E;
                    } else {
                        total_photoheated += delta_E;
                    }
                }
            }
        }
    }

    gas.diag.cooling_failed = non_converged_count;
    gas.budget.radiated += total_radiated;
    gas.budget.photoheated += total_photoheated;
}
