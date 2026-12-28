#include "config.h"

#include <cmath>

#include "constants.h"
#include "ini.h"
#include "math_utils.h"

constexpr double base_box_mass = 1.0;

void Config::init_derived_units() {
    // Length
    unit_length_mpc = box_size_mpc_1d / domain_size_1d;

    // Time
    // Conversion factor to turn the base Hubble constant (100 km/s/Mpc) into
    // inverse Gigayears (1/Gyr).
    // 100 * (3.15576e16 s / Gyr) / (3.085677e19 km / Mpc) = 0.10227
    constexpr double km100_sMpc_to_gyr_inv = 0.10227;
    // Calculate physical H0 in 1/Gyr and dimensionless code H0
    // (matter-dominated)
    double H0_phys_gyr_inv = km100_sMpc_to_gyr_inv * hubble_h;
    double H0_code = 2.0 / (3.0 * std::sqrt(omega_m));
    // Set how many physical Gigayears correspond to 1.0 unit of code time
    unit_time_gyr = H0_code / H0_phys_gyr_inv;

    // Velocity
    // Velocity is Length / Time. When dividing unit_length_mpc by
    // unit_time_gyr, the 0.10227 conversion mathematically cancels out.
    // We are left with the base 100 km/s/Mpc multiplied by the inverse of the
    // 2/3 scaling factor defined in H0_code. (100 * 3/2 = 150.0)
    constexpr double hubble_velocity_scaling = 150;
    unit_velocity_kms = unit_length_mpc * hubble_velocity_scaling * hubble_h *
                        std::sqrt(omega_m);
    unit_velocity_cgs = unit_velocity_kms * 1e5;

    // Mass
    // Base critical density of the universe: (3 * H0^2) / (8 * pi * G)
    // Evaluated for a baseline H0 = 100 km/s/Mpc, and converted into
    // units of Solar Masses per cubic Megaparsec (M_sun / Mpc^3)
    constexpr double rho_crit_base_msun_mpc3 = 2.775e11;
    double rho_crit = rho_crit_base_msun_mpc3 * (hubble_h * hubble_h);
    double box_volume_mpc3 =
        box_size_mpc_1d * box_size_mpc_1d * box_size_mpc_1d;
    double base_box_mass_msun = omega_m * rho_crit * box_volume_mpc3;
    unit_mass_msun = base_box_mass_msun / base_box_mass;

    // Thermodynamics derived factors
    // T = u * (gamma - 1) * mu * m_p / k_B
    double V_unit_m_s = unit_velocity_kms * 1000.0;
    factor_u_to_t = (V_unit_m_s * V_unit_m_s) * (gamma - 1.0) * primordial_mu *
                    Constants::M_P_SI / Constants::K_B_SI;
    factor_t_to_u = 1.0 / factor_u_to_t;

    // Density conversion: Code -> CGS (g/cm^3)
    double mass_cgs = unit_mass_msun * Constants::MSUN_CGS;
    double length_cgs = unit_length_mpc * Constants::MPC_CGS;
    double vol_cgs = length_cgs * length_cgs * length_cgs;
    unit_density_cgs = mass_cgs / vol_cgs;

    // Cooling rate conversion: (erg/g/s) -> Code (u_code / t_code)
    double u_unit_cgs = unit_velocity_cgs * unit_velocity_cgs;
    double t_unit_cgs = unit_time_gyr * Constants::GYR_CGS;
    cooling_conversion_factor = t_unit_cgs / u_unit_cgs;
}

void Config::compute_derived_data() {
    mesh_size.x = mesh_size_1d;
    mesh_size.y = mesh_size_1d;
    mesh_size.z = mesh_size_1d;

    box_size_mpc.x = box_size_mpc_1d;
    box_size_mpc.y = box_size_mpc_1d;
    box_size_mpc.z = box_size_mpc_1d;

    domain_size.x = domain_size_1d;
    domain_size.y = domain_size_1d;
    domain_size.z = domain_size_1d;

    domain_size.x *= domain_size_x_factor;
    mesh_size.x *= domain_size_x_factor;
    box_size_mpc.x *= domain_size_x_factor;

    cell_size = domain_size_1d / mesh_size_1d;
    cell_volume = cell_size * cell_size * cell_size;
    omega_dm = omega_m - omega_baryon;
    cutoff_radius_cells = cutoff_radius_factor * pm_smoothing_cells;
    cutoff_radius = cutoff_radius_cells * cell_size;
    cutoff_radius_squared = cutoff_radius * cutoff_radius;

    const size_t x_fac = static_cast<size_t>(domain_size_x_factor);
    const size_t n_dm_1d = static_cast<size_t>(num_dm_particles_1d);
    const size_t n_gas_1d = static_cast<size_t>(num_gas_particles_1d);

    num_dm_particles = x_fac * n_dm_1d * n_dm_1d * n_dm_1d;
    num_gas_particles = x_fac * n_gas_1d * n_gas_1d * n_gas_1d;

    const double base_box_volume_code =
        domain_size_1d * domain_size_1d * domain_size_1d;
    G = base_box_volume_code / (6.0 * M_PI * base_box_mass);

    int active_particles_1d =
        std::max(num_dm_particles_1d, num_gas_particles_1d);
    if (active_particles_1d == 0) active_particles_1d = mesh_size_1d;

    double mean_interparticle_spacing =
        domain_size_1d / static_cast<double>(active_particles_1d);

    base_comoving_softening =
        mean_interparticle_spacing * comoving_softening_factor;

    const double dynamical_time = 1.0 / std::sqrt(G);
    double raw_fixed_dt = max_dt_dynamical_factor * dynamical_time;
    // Snap to the nearest lower power of 2
    fixed_dt = std::pow(2.0, std::floor(std::log2(raw_fixed_dt)));
    timebase_to_float = fixed_dt / static_cast<double>(TimeConstants::TIMEBASE);
    ti_pm_step = TimeConstants::TIMEBASE >> pm_max_bin_depth;
    if (ti_pm_step == 0) ti_pm_step = 1;

    double base_gas_mass = base_box_mass * (omega_baryon / omega_m);
    mean_gas_density_code = base_gas_mass / base_box_volume_code;

    init_derived_units();
}

void Config::load(const std::string& filename) {
    Ini config_file;
    config_file.load(filename);

    domain_size_x_factor = config_file.get_int("domain", "domain_size_x_factor",
                                               domain_size_x_factor);
    mesh_size_1d = config_file.get_int("domain", "mesh_size_1d", mesh_size_1d);
    num_dm_particles_1d = config_file.get_int("domain", "num_dm_particles_1d",
                                              num_dm_particles_1d);
    num_gas_particles_1d = config_file.get_int("domain", "num_gas_particles_1d",
                                               num_gas_particles_1d);
    box_size_mpc_1d =
        config_file.get_double("domain", "box_size_mpc", box_size_mpc_1d);

    omega_baryon =
        config_file.get_double("cosmology", "omega_baryon", omega_baryon);
    omega_m = config_file.get_double("cosmology", "omega_m", omega_m);
    omega_lambda =
        config_file.get_double("cosmology", "omega_lambda", omega_lambda);
    hubble_h = config_file.get_double("cosmology", "hubble_h", hubble_h);
    expanding_universe = config_file.get_bool("cosmology", "expanding_universe",
                                              expanding_universe);
    sigma_8 = config_file.get_double("cosmology", "sigma_8", sigma_8);
    spectral_index =
        config_file.get_double("cosmology", "spectral_index", spectral_index);

    comoving_softening_factor = config_file.get_double(
        "gravity", "comoving_softening_factor", comoving_softening_factor);
    softening_cap_a = config_file.get_double(
        "gravity", "softening_cap_scale_factor", softening_cap_a);
    use_adaptive_softening_gas = config_file.get_bool(
        "gravity", "use_adaptive_softening_gas", use_adaptive_softening_gas);
    use_adaptive_softening_dm = config_file.get_bool(
        "gravity", "use_adaptive_softening_dm", use_adaptive_softening_dm);
    use_pm = config_file.get_bool("gravity", "use_pm", use_pm);
    use_pp = config_file.get_bool("gravity", "use_pp", use_pp);
    cutoff_radius_factor = config_file.get_double(
        "gravity", "cutoff_radius_factor", cutoff_radius_factor);
    pm_smoothing_cells = config_file.get_double("gravity", "pm_smoothing_cells",
                                                pm_smoothing_cells);
    tree_opening_angle = config_file.get_double("gravity", "tree_opening_angle",
                                                tree_opening_angle);
    pm_max_bin_depth =
        config_file.get_int("gravity", "pm_max_bin_depth", pm_max_bin_depth);

    std::string ics_str = config_file.get(
        "initial_conditions", "setup", InitialConfig::to_string(initial_setup));
    initial_setup = InitialConfig::from_string(ics_str);
    use_glass =
        config_file.get_bool("initial_conditions", "use_glass", use_glass);
    fixed_ics =
        config_file.get_bool("initial_conditions", "fixed_ics", fixed_ics);
    initial_gas_temperature_k = config_file.get_double(
        "initial_conditions", "initial_gas_temp_k", initial_gas_temperature_k);
    seed_metallicity_solar = config_file.get_double(
        "initial_conditions", "seed_metallicity_solar", seed_metallicity_solar);
    seed = config_file.get_int("initial_conditions", "seed", seed);
    glass_folder_path = config_file.get("initial_conditions",
                                        "glass_folder_path", glass_folder_path);

    target_neighbors =
        config_file.get_double("hydro", "target_neighbors", target_neighbors);
    neighbor_tolerance = config_file.get_double("hydro", "neighbor_tolerance",
                                                neighbor_tolerance);
    max_iterations =
        config_file.get_int("hydro", "max_iterations", max_iterations);
    min_hsml_fraction =
        config_file.get_double("hydro", "min_hsml_fraction", min_hsml_fraction);
    max_condition_number = config_file.get_double(
        "hydro", "max_condition_number", max_condition_number);
    use_exact_riemann =
        config_file.get_bool("hydro", "use_exact_riemann", use_exact_riemann);
    gradient_limiter_beta_max = config_file.get_double(
        "hydro", "gradient_limiter_beta_max", gradient_limiter_beta_max);
    gradient_limiter_beta_min = config_file.get_double(
        "hydro", "gradient_limiter_beta_min", gradient_limiter_beta_min);
    pairwise_limiter_psi1 = config_file.get_double(
        "hydro", "pairwise_limiter_psi1", pairwise_limiter_psi1);
    pairwise_limiter_psi2 = config_file.get_double(
        "hydro", "pairwise_limiter_psi2", pairwise_limiter_psi2);
    enable_metal_diffusion = config_file.get_bool(
        "hydro", "enable_metal_diffusion", enable_metal_diffusion);
    metal_diffusion_coeff = config_file.get_double(
        "hydro", "metal_diffusion_coeff", metal_diffusion_coeff);
    dual_metric_epsilon = config_file.get_double("hydro", "dual_metric_epsilon",
                                                 dual_metric_epsilon);

    gamma = config_file.get_double("thermodynamics", "gamma", gamma);
    primordial_mu = config_file.get_double("thermodynamics", "primordial_mu",
                                           primordial_mu);
    temp_floor_k =
        config_file.get_double("thermodynamics", "temp_floor_k", temp_floor_k);
    dual_energy_threshold = config_file.get_double(
        "thermodynamics", "dual_energy_threshold", dual_energy_threshold);
    entropy_switch_akin = config_file.get_double(
        "thermodynamics", "entropy_switch_alpha_kin", entropy_switch_akin);
    entropy_switch_agrav = config_file.get_double(
        "thermodynamics", "entropy_switch_alpha_grav", entropy_switch_agrav);
    use_effective_eos = config_file.get_bool(
        "thermodynamics", "use_effective_eos", use_effective_eos);
    eos_gamma =
        config_file.get_double("thermodynamics", "eos_gamma", eos_gamma);
    eos_temp_k =
        config_file.get_double("thermodynamics", "eos_temp_k", eos_temp_k);
    eos_mu = config_file.get_double("thermodynamics", "eos_mu", eos_mu);
    eos_density_threshold_cgs =
        config_file.get_double("thermodynamics", "eos_density_threshold_cgs",
                               eos_density_threshold_cgs);
    eos_overdensity_threshold =
        config_file.get_double("thermodynamics", "eos_overdensity_threshold",
                               eos_overdensity_threshold);

    enable_cooling =
        config_file.get_bool("cooling", "enable_cooling", enable_cooling);
    cooling_table_path =
        config_file.get("cooling", "cooling_table_path", cooling_table_path);

    enable_star_formation = config_file.get_bool(
        "stars", "enable_star_formation", enable_star_formation);
    sf_density_threshold_cgs = config_file.get_double(
        "stars", "sf_density_threshold_cgs", sf_density_threshold_cgs);
    sf_overdensity_threshold = config_file.get_double(
        "stars", "sf_overdensity_threshold", sf_overdensity_threshold);
    sf_max_temp_k =
        config_file.get_double("stars", "sf_max_temp_k", sf_max_temp_k);
    sf_efficiency =
        config_file.get_double("stars", "sf_efficiency", sf_efficiency);
    sf_require_converging_flow = config_file.get_bool(
        "stars", "sf_require_converging_flow", sf_require_converging_flow);
    sf_eos_temp_margin_dex = config_file.get_double(
        "stars", "sf_eos_temp_margin_dex", sf_eos_temp_margin_dex);

    enable_sn_feedback =
        config_file.get_bool("stars", "enable_sn_feedback", enable_sn_feedback);
    sn_delay_myr =
        config_file.get_double("stars", "sn_delay_myr", sn_delay_myr);
    sn_delta_t_k =
        config_file.get_double("stars", "sn_delta_t_k", sn_delta_t_k);
    sn_f_th = config_file.get_double("stars", "sn_f_th", sn_f_th);
    sn_energy_per_msun_erg = config_file.get_double(
        "stars", "sn_energy_per_msun_erg", sn_energy_per_msun_erg);
    sn_mu_ionized =
        config_file.get_double("stars", "sn_mu_ionized", sn_mu_ionized);

    sn_metal_yield =
        config_file.get_double("stars", "sn_metal_yield", sn_metal_yield);

    enable_stellar_mass_return = config_file.get_bool(
        "stars", "enable_stellar_mass_return", enable_stellar_mass_return);
    stellar_mass_return_f0 = config_file.get_double(
        "stars", "stellar_mass_return_f0", stellar_mass_return_f0);
    stellar_mass_return_lambda_myr =
        config_file.get_double("stars", "stellar_mass_return_lambda_myr",
                               stellar_mass_return_lambda_myr);
    stellar_mass_return_t0_myr = config_file.get_double(
        "stars", "stellar_mass_return_t0_myr", stellar_mass_return_t0_myr);
    stellar_mass_return_max_frac = config_file.get_double(
        "stars", "stellar_mass_return_max_frac", stellar_mass_return_max_frac);
    stellar_mass_return_min_step_frac =
        config_file.get_double("stars", "stellar_mass_return_min_step_frac",
                               stellar_mass_return_min_step_frac);
    agb_metal_yield =
        config_file.get_double("stars", "agb_metal_yield", agb_metal_yield);

    max_dt_dynamical_factor = config_file.get_double(
        "time", "max_dt_dynamical_factor", max_dt_dynamical_factor);
    a_start = config_file.get_double("time", "a_start", a_start);
    a_end = config_file.get_double("time", "a_end", a_end);
    hydro_courant_factor = config_file.get_double(
        "time", "hydro_courant_factor", hydro_courant_factor);
    gravity_accuracy_eta = config_file.get_double(
        "time", "gravity_accuracy_eta", gravity_accuracy_eta);
    max_cycles = config_file.get_int("time", "max_cycles", max_cycles);
    individual_particle_timesteps = config_file.get_bool(
        "time", "individual_particle_time", individual_particle_timesteps);

    save_HDF5_every_delta_a = config_file.get_double(
        "output", "save_hdf5_every_delta_a", save_HDF5_every_delta_a);
    debug_info_every_seconds = config_file.get_double(
        "output", "debug_info_every_seconds", debug_info_every_seconds);
    outputs_folder_path =
        config_file.get("output", "outputs_folder_path", outputs_folder_path);

    num_threads = config_file.get_int("HPC", "num_threads", num_threads);

    if (domain_size_x_factor < 1) {
        throw std::runtime_error(
            "Error: domain_size_x_factor must be at least 1.");
    }
    if (omega_m <= 0) {
        throw std::runtime_error("Error: omega_m must be greater than zero.");
    }
    if (omega_baryon > omega_m) {
        throw std::runtime_error(
            "Error: omega_baryon cannot be larger than total omega_m.");
    }
    if (omega_baryon < 0.0) {
        throw std::runtime_error("Error: omega_baryon cannot be negative.");
    }
    if (expanding_universe) {
        if (omega_lambda < 0.0) {
            throw std::runtime_error(
                "Error: omega_lambda must be non-negative for expanding "
                "cosmologies.");
        }
        constexpr double flatness_tol = 1e-4;
        const double omega_total = omega_m + omega_lambda;
        if (std::abs(omega_total - 1.0) > flatness_tol) {
            throw std::runtime_error(
                "Error: Expanding cosmology requires a flat universe "
                "(omega_m + omega_lambda = 1.0), got " +
                std::to_string(omega_total) + ".");
        }
    }

    if (hubble_h <= 0.0 || hubble_h > 2.0) {
        throw std::runtime_error(
            "Error: Invalid hubble_h. Expected the dimensionless parameter h "
            "(typically ~0.7).");
    }
    if (a_start < 0) {
        throw std::runtime_error("Error: a_start can't be negative.");
    }
    if (mesh_size_1d <= 4) {
        throw std::runtime_error(
            "Error: mesh_size_1d must be greater or equal than 4.");
    }
    if (num_dm_particles_1d + num_gas_particles_1d <= 0 ||
        num_dm_particles_1d < 0 || num_gas_particles_1d < 0) {
        throw std::runtime_error(
            "Error: num_dm_particles_1d and num_gas_particles_1d must be zero "
            "or greater, and both can't be zero.");
    }
    if (pm_max_bin_depth < 0 ||
        pm_max_bin_depth > TimeConstants::MAX_TIMESTEP_BIN_DEPTH) {
        throw std::runtime_error(
            "Error: pm_max_bin_depth must be between 0 and "
            "MAX_TIMESTEP_BIN_DEPTH.");
    }
    if (stellar_mass_return_max_frac < 0.0 ||
        stellar_mass_return_max_frac >= 1.0) {
        throw std::runtime_error(
            "Error: stellar_mass_return_max_frac must be in [0.0, 1.0).");
    }
    if (stellar_mass_return_lambda_myr <= 0.0) {
        throw std::runtime_error(
            "Error: stellar_mass_return_lambda_myr must be > 0.");
    }

    compute_derived_data();
}
