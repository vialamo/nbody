#include "hdf5_writer.h"

#include <algorithm>
#include <iostream>
#include <thread>

#include "config.h"
#include "cooling.h"
#include "state.h"
#include "thermodynamics.h"
#include "types.h"

namespace {
// Default chunk size: 64K elements (~512 KB for 1D doubles, ~1.5 MB for 3D
// doubles)
constexpr hsize_t DEFAULT_CHUNK_ELEMS = 65536;
constexpr int DEFLATE_LEVEL = 4;  // 1 (fast) to 9 (max compression)

H5::DSetCreatPropList make_compressed_plist_1d(size_t n_elems) {
    H5::DSetCreatPropList plist;
    if (n_elems > 0) {
        hsize_t chunk_dims[1] = {
            std::min<hsize_t>(n_elems, DEFAULT_CHUNK_ELEMS)};
        plist.setChunk(1, chunk_dims);
        plist.setShuffle();
        plist.setDeflate(DEFLATE_LEVEL);
    }
    return plist;
}

H5::DSetCreatPropList make_compressed_plist_2d(size_t n_rows, size_t n_cols) {
    H5::DSetCreatPropList plist;
    if (n_rows > 0 && n_cols > 0) {
        hsize_t chunk_dims[2] = {std::min<hsize_t>(n_rows, DEFAULT_CHUNK_ELEMS),
                                 static_cast<hsize_t>(n_cols)};
        plist.setChunk(2, chunk_dims);
        plist.setShuffle();
        plist.setDeflate(DEFLATE_LEVEL);
    }
    return plist;
}
}  // namespace

void HDF5Writer::write_particle_vec(H5::Group& group, const char* dataset_name,
                                    const std::vector<double>& vec) {
    hsize_t dims[1] = {vec.size()};
    H5::DataSpace dataspace(1, dims);
    H5::DSetCreatPropList plist = make_compressed_plist_1d(vec.size());

    H5::DataSet dataset = group.createDataSet(
        dataset_name, H5::PredType::NATIVE_DOUBLE, dataspace, plist);
    if (!vec.empty()) {
        dataset.write(vec.data(), H5::PredType::NATIVE_DOUBLE);
    }
    dataset.close();
}

void HDF5Writer::write_particle_vec(H5::Group& group, const char* dataset_name,
                                    const std::vector<uint8_t>& vec) {
    hsize_t dims[1] = {vec.size()};
    H5::DataSpace dataspace(1, dims);
    H5::DSetCreatPropList plist = make_compressed_plist_1d(vec.size());

    H5::DataSet dataset = group.createDataSet(
        dataset_name, H5::PredType::NATIVE_UINT8, dataspace, plist);
    if (!vec.empty()) {
        dataset.write(vec.data(), H5::PredType::NATIVE_UINT8);
    }
    dataset.close();
}

void HDF5Writer::write_particle_vec3d(H5::Group& group,
                                      const char* dataset_name,
                                      const std::vector<Eigen::Vector3d>& vec) {
    if (vec.empty()) return;

    hsize_t dims[2] = {vec.size(), 3};
    H5::DataSpace dataspace(2, dims);
    H5::DSetCreatPropList plist = make_compressed_plist_2d(vec.size(), 3);

    H5::DataSet dataset = group.createDataSet(
        dataset_name, H5::PredType::NATIVE_DOUBLE, dataspace, plist);
    dataset.write(vec.data(), H5::PredType::NATIVE_DOUBLE);
    dataset.close();
}

void HDF5Writer::set_attr_double(H5::H5Object& obj, const char* attr_name,
                                 double value) {
    H5::DataSpace scalar_space(H5S_SCALAR);
    H5::Attribute attr = obj.createAttribute(
        attr_name, H5::PredType::NATIVE_DOUBLE, scalar_space);
    attr.write(H5::PredType::NATIVE_DOUBLE, &value);
    attr.close();
}

void HDF5Writer::set_attr_int(H5::H5Object& obj, const char* attr_name,
                              int value) {
    H5::DataSpace scalar_space(H5S_SCALAR);
    H5::Attribute attr =
        obj.createAttribute(attr_name, H5::PredType::NATIVE_INT, scalar_space);
    attr.write(H5::PredType::NATIVE_INT, &value);
    attr.close();
}

void HDF5Writer::set_attr_bool(H5::H5Object& obj, const char* attr_name,
                               bool value) {
    int int_val = value ? 1 : 0;
    set_attr_int(obj, attr_name, int_val);
}

void HDF5Writer::set_attr_string(H5::H5Object& obj, const char* attr_name,
                                 const std::string& str) {
    H5::DataSpace scalar_space(H5S_SCALAR);
    H5::StrType str_type(H5::PredType::C_S1, str.length() + 1);
    H5::Attribute attr = obj.createAttribute(attr_name, str_type, scalar_space);
    attr.write(str_type, str.c_str());
    attr.close();
}

HDF5Writer::HDF5Writer(const std::string& run_dir, const Config& config)
    : output_directory(run_dir) {}

HDF5Writer::~HDF5Writer() {}

void HDF5Writer::save_snapshot(int snapshot_index, int cycle_count,
                               const SimState& state, const Config& config,
                               const TimestepInfo& ts) {
    char filename[256];
    snprintf(filename, sizeof(filename), "%s/snapshot_%04d.hdf5",
             output_directory.c_str(), snapshot_index);

    constexpr int max_retries = 3;
    bool success = false;

    for (int attempt = 1; attempt <= max_retries; ++attempt) {
        try {
            H5::H5File file(filename, H5F_ACC_TRUNC);

            H5::Group root_group = file.openGroup("/");

            // ====================================================================
            // SNAPSHOT HEADER
            // ====================================================================
            H5::Group header_group = root_group.createGroup("Header");
            set_attr_double(header_group, "scale_factor", state.scale_factor);
            set_attr_double(header_group, "simulation_time", state.total_time);
            set_attr_double(header_group, "softening_length",
                            state.gravity.softening_length);
            set_attr_double(header_group, "dt_macro", ts.dt_macro);
            set_attr_double(header_group, "dt_grav", ts.dt_grav);
            set_attr_double(header_group, "dt_hydro", ts.dt_hydro);
            set_attr_double(header_group, "dt_cool", ts.dt_cool);
            header_group.close();

            // ====================================================================
            // CONFIGURATION
            // ====================================================================
            H5::Group config_group = root_group.createGroup("Config");

            // [domain]
            set_attr_double(config_group, "domain_size", config.domain_size_1d);
            set_attr_int(config_group, "domain_size_x_factor",
                         config.domain_size_x_factor);
            set_attr_double(config_group, "domain_size_x",
                            config.domain_size.x);
            set_attr_double(config_group, "domain_size_y",
                            config.domain_size.y);
            set_attr_double(config_group, "domain_size_z",
                            config.domain_size.z);
            set_attr_double(config_group, "box_size_mpc",
                            config.box_size_mpc_1d);
            set_attr_int(config_group, "mesh_size_1d", config.mesh_size_1d);
            set_attr_int(config_group, "num_dm_particles_1d",
                         config.num_dm_particles_1d);
            set_attr_int(config_group, "num_gas_particles_1d",
                         config.num_gas_particles_1d);

            // [cosmology]
            set_attr_double(config_group, "omega_baryon", config.omega_baryon);
            set_attr_double(config_group, "omega_m", config.omega_m);
            set_attr_double(config_group, "omega_lambda", config.omega_lambda);
            set_attr_double(config_group, "hubble_h", config.hubble_h);
            set_attr_double(config_group, "spectral_index",
                            config.spectral_index);
            set_attr_double(config_group, "sigma_8", config.sigma_8);
            set_attr_bool(config_group, "expanding_universe",
                          config.expanding_universe);

            // [gravity]
            set_attr_double(config_group, "comoving_softening_factor",
                            config.comoving_softening_factor);
            set_attr_double(config_group, "softening_cap_scale_factor",
                            config.softening_cap_a);
            set_attr_bool(config_group, "use_pm", config.use_pm);
            set_attr_bool(config_group, "use_pp", config.use_pp);
            set_attr_double(config_group, "pm_smoothing_cells",
                            config.pm_smoothing_cells);
            set_attr_double(config_group, "cutoff_radius_factor",
                            config.cutoff_radius_factor);

            // [initial_conditions]
            set_attr_string(config_group, "setup",
                            InitialConfig::to_string(config.initial_setup));
            set_attr_bool(config_group, "use_glass", config.use_glass);
            set_attr_bool(config_group, "fixed_ics", config.fixed_ics);
            set_attr_double(config_group, "initial_gas_temp_k",
                            config.initial_gas_temperature_k);
            set_attr_double(config_group, "seed_metallicity_solar",
                            config.seed_metallicity_solar);
            set_attr_int(config_group, "seed", config.seed);
            set_attr_string(config_group, "glass_folder_path",
                            config.glass_folder_path);

            // [hydro]
            set_attr_double(config_group, "target_neighbors",
                            config.target_neighbors);
            set_attr_double(config_group, "neighbor_tolerance",
                            config.neighbor_tolerance);
            set_attr_int(config_group, "max_iterations", config.max_iterations);
            set_attr_double(config_group, "min_hsml_fraction",
                            config.min_hsml_fraction);
            set_attr_double(config_group, "max_condition_number",
                            config.max_condition_number);
            set_attr_bool(config_group, "use_exact_riemann",
                          config.use_exact_riemann);
            set_attr_double(config_group, "gradient_limiter_beta_max",
                            config.gradient_limiter_beta_max);
            set_attr_double(config_group, "gradient_limiter_beta_min",
                            config.gradient_limiter_beta_min);
            set_attr_double(config_group, "pairwise_limiter_psi1",
                            config.pairwise_limiter_psi1);
            set_attr_double(config_group, "pairwise_limiter_psi2",
                            config.pairwise_limiter_psi2);
            set_attr_bool(config_group, "enable_metal_diffusion",
                          config.enable_metal_diffusion);
            set_attr_double(config_group, "metal_diffusion_coeff",
                            config.metal_diffusion_coeff);

            // [thermodynamics]
            set_attr_double(config_group, "gamma", config.gamma);
            set_attr_double(config_group, "primordial_mu",
                            config.primordial_mu);
            set_attr_double(config_group, "temp_floor_k", config.temp_floor_k);
            set_attr_double(config_group, "dual_energy_threshold",
                            config.dual_energy_threshold);
            set_attr_double(config_group, "entropy_switch_alpha_kin",
                            config.entropy_switch_akin);
            set_attr_double(config_group, "entropy_switch_alpha_grav",
                            config.entropy_switch_agrav);
            set_attr_bool(config_group, "use_effective_eos",
                          config.use_effective_eos);
            set_attr_double(config_group, "eos_gamma", config.eos_gamma);
            set_attr_double(config_group, "eos_temp_k", config.eos_temp_k);
            set_attr_double(config_group, "eos_mu", config.eos_mu);
            set_attr_double(config_group, "eos_density_threshold_cgs",
                            config.eos_density_threshold_cgs);
            set_attr_double(config_group, "eos_overdensity_threshold",
                            config.eos_overdensity_threshold);

            // [cooling]
            set_attr_bool(config_group, "enable_cooling",
                          config.enable_cooling);
            set_attr_string(config_group, "cooling_table_path",
                            config.cooling_table_path);

            // [stars]
            set_attr_bool(config_group, "enable_star_formation",
                          config.enable_star_formation);
            set_attr_double(config_group, "sf_density_threshold_cgs",
                            config.sf_density_threshold_cgs);
            set_attr_double(config_group, "sf_overdensity_threshold",
                            config.sf_overdensity_threshold);
            set_attr_double(config_group, "sf_max_temp_k",
                            config.sf_max_temp_k);
            set_attr_double(config_group, "sf_efficiency",
                            config.sf_efficiency);
            set_attr_bool(config_group, "sf_require_converging_flow",
                          config.sf_require_converging_flow);
            set_attr_double(config_group, "sf_eos_temp_margin_dex",
                            config.sf_eos_temp_margin_dex);
            set_attr_bool(config_group, "enable_sn_feedback",
                          config.enable_sn_feedback);
            set_attr_double(config_group, "sn_delay_myr", config.sn_delay_myr);
            set_attr_double(config_group, "sn_delta_t_k", config.sn_delta_t_k);
            set_attr_double(config_group, "sn_f_th", config.sn_f_th);
            set_attr_double(config_group, "sn_energy_per_msun_erg",
                            config.sn_energy_per_msun_erg);
            set_attr_double(config_group, "sn_mu_ionized",
                            config.sn_mu_ionized);
            set_attr_double(config_group, "sn_metal_yield",
                            config.sn_metal_yield);
            set_attr_bool(config_group, "enable_stellar_mass_return",
                          config.enable_stellar_mass_return);
            set_attr_double(config_group, "stellar_mass_return_f0",
                            config.stellar_mass_return_f0);
            set_attr_double(config_group, "stellar_mass_return_lambda_myr",
                            config.stellar_mass_return_lambda_myr);
            set_attr_double(config_group, "stellar_mass_return_t0_myr",
                            config.stellar_mass_return_t0_myr);
            set_attr_double(config_group, "stellar_mass_return_max_frac",
                            config.stellar_mass_return_max_frac);
            set_attr_double(config_group, "stellar_mass_return_min_step_frac",
                            config.stellar_mass_return_min_step_frac);
            set_attr_double(config_group, "agb_metal_yield",
                            config.agb_metal_yield);

            // [time]
            set_attr_double(config_group, "max_dt_dynamical_factor",
                            config.max_dt_dynamical_factor);
            set_attr_double(config_group, "gravity_accuracy_eta",
                            config.gravity_accuracy_eta);
            set_attr_double(config_group, "hydro_courant_factor",
                            config.hydro_courant_factor);
            set_attr_double(config_group, "a_start", config.a_start);
            set_attr_double(config_group, "a_end", config.a_end);
            set_attr_bool(config_group, "individual_particle_time",
                          config.individual_particle_timesteps);

            // [HPC]
            set_attr_int(config_group, "num_threads", config.num_threads);
            set_attr_bool(config_group, "use_gpu", config.using_GPU);

            // Global system physics
            set_attr_double(config_group, "G", config.G);
            config_group.close();

            // ====================================================================
            // PHYSICAL UNITS
            // ====================================================================
            H5::Group units_group = root_group.createGroup("Units");
            set_attr_double(units_group, "unit_length_in_mpc",
                            config.unit_length_mpc);
            set_attr_double(units_group, "unit_time_in_gyr",
                            config.unit_time_gyr);
            set_attr_double(units_group, "unit_velocity_in_kms",
                            config.unit_velocity_kms);
            set_attr_double(units_group, "unit_velocity_in_cgs",
                            config.unit_velocity_cgs);
            set_attr_double(units_group, "unit_mass_in_msun",
                            config.unit_mass_msun);
            set_attr_double(units_group, "unit_density_in_cgs",
                            config.unit_density_cgs);
            set_attr_double(units_group, "factor_u_to_t", config.factor_u_to_t);
            units_group.close();

            // DM
            H5::Group dm_group = root_group.createGroup("DM");
            const DMParticleSystem& dm = state.dm;
            set_attr_double(dm_group, "cumulative_gravitational_work",
                            dm.budget.gravitational_work);
            set_attr_double(dm_group, "cumulative_expansion_work",
                            dm.budget.expansion_work);

            write_particle_vec(dm_group, "position_x", dm.pos_x);
            write_particle_vec(dm_group, "position_y", dm.pos_y);
            write_particle_vec(dm_group, "position_z", dm.pos_z);

            write_particle_vec(dm_group, "velocity_x", dm.vel_x);
            write_particle_vec(dm_group, "velocity_y", dm.vel_y);
            write_particle_vec(dm_group, "velocity_z", dm.vel_z);

            write_particle_vec(dm_group, "acceleration_x", dm.acc_x);
            write_particle_vec(dm_group, "acceleration_y", dm.acc_y);
            write_particle_vec(dm_group, "acceleration_z", dm.acc_z);

            write_particle_vec(dm_group, "mass", dm.mass);
            if (config.use_adaptive_softening_dm) {
                write_particle_vec(dm_group, "density", dm.rho);
            }
            dm_group.close();

            // Gas
            H5::Group gas_group = root_group.createGroup("Gas");
            const GasParticleSystem& gas = state.gas;
            set_attr_double(gas_group, "cumulative_radiated_energy",
                            gas.budget.radiated);
            set_attr_double(gas_group, "cumulative_photoheating_energy",
                            gas.budget.photoheated);
            set_attr_double(gas_group, "cumulative_gravitational_work",
                            gas.budget.gravitational_work);
            set_attr_double(gas_group, "cumulative_expansion_work",
                            gas.budget.expansion_work);
            set_attr_double(gas_group, "cumulative_entropy_switch_energy",
                            gas.budget.entropy_switch);
            set_attr_double(gas_group, "cumulative_def_switch_energy",
                            gas.budget.def_switch);
            set_attr_double(gas_group, "cumulative_floor_injected_energy",
                            gas.budget.floor_injection);
            set_attr_double(gas_group, "cumulative_sf_ke_transfer",
                            gas.budget.sf_ke_transfer);
            set_attr_double(gas_group, "cumulative_sf_thermal_loss",
                            gas.budget.sf_thermal_loss);
            set_attr_double(gas_group, "cumulative_sn_feedback_energy",
                            gas.budget.sn_feedback_energy);

            write_particle_vec(gas_group, "position_x", gas.pos_x);
            write_particle_vec(gas_group, "position_y", gas.pos_y);
            write_particle_vec(gas_group, "position_z", gas.pos_z);
            write_particle_vec(gas_group, "velocity_x", gas.vel_x);
            write_particle_vec(gas_group, "velocity_y", gas.vel_y);
            write_particle_vec(gas_group, "velocity_z", gas.vel_z);
            write_particle_vec(gas_group, "acceleration_x", gas.acc_x);
            write_particle_vec(gas_group, "acceleration_y", gas.acc_y);
            write_particle_vec(gas_group, "acceleration_z", gas.acc_z);
            write_particle_vec(gas_group, "mass", gas.mass);
            write_particle_vec(gas_group, "smoothing_length", gas.h);
            write_particle_vec(gas_group, "density", gas.rho);

            write_particle_vec(gas_group, "pressure", gas.pressure);
            write_particle_vec(gas_group, "internal_energy", gas.u);
            write_particle_vec(gas_group, "entropy", gas.entropy);
            write_particle_vec(gas_group, "total_energy", gas.total_energy);
            write_particle_vec(gas_group, "metal_fraction", gas.metal_frac);

            std::vector<double> temp_vec(gas.num_particles);
            for (size_t i = 0; i < gas.num_particles; ++i) {
                temp_vec[i] = Thermodynamics::get_temp_from_internal_energy(
                    gas.u[i], state.scale_factor, config);
            }
            write_particle_vec(gas_group, "temperature", temp_vec);

            // Debugging
            write_particle_vec3d(gas_group, "grad_p", gas.grad_p);
            write_particle_vec(gas_group, "condition_number", gas.cond_num);
            write_particle_vec(gas_group, "n_enc", gas.n_enc_final);
            gas_group.close();

            // Stars
            const StarParticleSystem& stars = state.stars;
            if (stars.num_particles > 0) {
                H5::Group stars_group = root_group.createGroup("Stars");

                set_attr_double(stars_group, "cumulative_gravitational_work",
                                stars.budget.gravitational_work);
                set_attr_double(stars_group, "cumulative_expansion_work",
                                stars.budget.expansion_work);
                set_attr_double(stars_group, "cumulative_sf_ke_transfer",
                                stars.budget.sf_ke_transfer);

                write_particle_vec(stars_group, "position_x", stars.pos_x);
                write_particle_vec(stars_group, "position_y", stars.pos_y);
                write_particle_vec(stars_group, "position_z", stars.pos_z);

                write_particle_vec(stars_group, "velocity_x", stars.vel_x);
                write_particle_vec(stars_group, "velocity_y", stars.vel_y);
                write_particle_vec(stars_group, "velocity_z", stars.vel_z);

                write_particle_vec(stars_group, "acceleration_x", stars.acc_x);
                write_particle_vec(stars_group, "acceleration_y", stars.acc_y);
                write_particle_vec(stars_group, "acceleration_z", stars.acc_z);

                write_particle_vec(stars_group, "mass", stars.mass);

                write_particle_vec(stars_group, "birth_time", stars.birth_time);
                write_particle_vec(stars_group, "initial_mass",
                                   stars.initial_mass);
                write_particle_vec(stars_group, "metal_frac", stars.metal_frac);
                write_particle_vec(stars_group, "has_exploded",
                                   stars.has_exploded);
                stars_group.close();
            }

            root_group.close();
            file.close();

            success = true;
            break;
        } catch (H5::Exception& e) {
            std::cerr << "[Warning] HDF5 write failed on attempt " << attempt
                      << " of " << max_retries << ".\n";
            e.printErrorStack();

            if (attempt < max_retries) {
                std::cerr << "Retrying in 5 seconds...\n";
                std::this_thread::sleep_for(std::chrono::seconds(5));
            }
        }
    }

    if (!success) {
        // FATAL: Throw a standard exception to be caught by main()
        throw std::runtime_error(
            "Fatal Error: Could not save HDF5 snapshot after multiple "
            "attempts. Aborting to save compute allocation.");
    }
}
