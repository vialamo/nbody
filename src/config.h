#pragma once
#include <algorithm>
#include <cctype>
#include <string>

#include "types.h"

enum class InitialSetup {
    Cosmological,
    RegularGrid,
    SodShockTube,
    SedovBlastwave,
    SoundWave,
    KelvinHelmholtz,
    EvrardCollapse,
    ZeldovichPancake,
    Count
};

namespace InitialConfig {

constexpr const char* const setup_names[] = {
    "cosmological", "regular_grid",     "sod_shock_tube",  "sedov_blastwave",
    "sound_wave",   "kelvin_helmholtz", "evrard_collapse", "zeldovich_pancake"};

inline std::string to_string(InitialSetup setup) {
    size_t idx = static_cast<size_t>(setup);
    if (idx < static_cast<size_t>(InitialSetup::Count)) {
        return setup_names[idx];
    }
    // Default fallback
    return setup_names[static_cast<size_t>(InitialSetup::Cosmological)];
}

inline InitialSetup from_string(std::string str) {
    // Lowercase the input in-place
    std::transform(str.begin(), str.end(), str.begin(),
                   [](unsigned char c) { return std::tolower(c); });

    for (size_t i = 0; i < static_cast<size_t>(InitialSetup::Count); ++i) {
        if (str == setup_names[i]) {
            return static_cast<InitialSetup>(i);
        }
    }
    // Default fallback
    return InitialSetup::Cosmological;
}

}  // namespace InitialConfig

struct Config {
    // Domain
    int domain_size_x_factor = 1;
    int mesh_size_1d = 64;
    int num_dm_particles_1d = 64;
    int num_gas_particles_1d = 64;
    double box_size_mpc_1d = 96.0;

    // Cosmology
    double omega_baryon = 0.045;
    double omega_m = 0.3;
    double omega_lambda = 0.7;
    double hubble_h = 0.7;
    double sigma_8 = 0.81;
    double spectral_index = 0.96;
    bool expanding_universe = true;

    // Gravity
    double comoving_softening_factor = 0.033;
    double softening_cap_a = 0.3;
    bool use_adaptive_softening_gas = false;
    bool use_adaptive_softening_dm = false;
    bool use_pm = true;
    bool use_pp = true;
    double cutoff_radius_factor = 4.5;
    double pm_smoothing_cells = 1.25;
    double tree_opening_angle = 0.5;
    int pm_max_bin_depth = TimeConstants::MAX_TIMESTEP_BIN_DEPTH;
    // PM runs every TIMEBASE >> pm_max_bin_depth
    // (0 = once per base step, 2 = 4x per base step,
    //  30 = every micro-step)

    // Initial conditions
    InitialSetup initial_setup = InitialSetup::Cosmological;
    bool use_glass = true;
    bool fixed_ics = false;
    double initial_gas_temperature_k = 50.0;
    double seed_metallicity_solar = 0.0;
    int seed = 42;
    std::string glass_folder_path = "";

    // Hydro
    double target_neighbors = 32.0;
    double neighbor_tolerance = 0.05;
    int max_iterations = 50;
    double min_hsml_fraction = 0.25;
    double max_condition_number = 5.0;
    bool use_exact_riemann = false;
    double gradient_limiter_beta_max = 2.0;
    double gradient_limiter_beta_min = 1.0;
    double pairwise_limiter_psi1 = 0.5;
    double pairwise_limiter_psi2 = 0.25;
    bool enable_metal_diffusion = true;
    double metal_diffusion_coeff = 0.05;
    double dual_metric_epsilon = 0.08;

    // Thermodynamics
    double gamma = 5.0 / 3.0;
    double primordial_mu = 1.22;  // Mean molecular weight for neutral
                                  // primordial gas (76% H, 24% He)
    double temp_floor_k = 2.73;
    double dual_energy_threshold = 0.001;
    double entropy_switch_akin = 0.001;
    double entropy_switch_agrav = 0.001;
    // Effective Equation of State (Schaye & Dalla Vecchia 2008 / PKDGRAV3)
    bool use_effective_eos = false;
    double eos_gamma = 4.0 / 3.0;  // Polytropic index (4/3=constant Jeans mass)
    double eos_temp_k = 10000.0;   // Normalization temperature T_eos [K]
    double eos_mu = 1.2285;  // Mean molecular weight for neutral primordial gas
    double eos_density_threshold_cgs =
        0.1;  // n_{H,*} [cm^-3] (typically matches sf_density_threshold_cgs)
    double eos_overdensity_threshold =
        55.0;  // delta_* (typically matches sf_overdensity_threshold)

    // Cooling
    bool enable_cooling = true;
    std::string cooling_table_path = "";

    // Star Formation (Stinson et al. 2006)
    bool enable_star_formation = false;
    double sf_density_threshold_cgs = 0.1;   // Physical n_H threshold [cm^-3]
    double sf_overdensity_threshold = 55.0;  // Cosmological rho / rho_bar_gas
    double sf_max_temp_k = 1.5e4;            // Max temperature [K]
    double sf_efficiency = 0.05;             // Efficiency per dynamical time
    bool sf_require_converging_flow = true;  // Require div(v) < 0
    double sf_eos_temp_margin_dex =
        0.5;  // Max log10(T / T_eos) when eEOS is active

    // Stellar Feedback (Dalla Vecchia & Schaye 2012)
    bool enable_sn_feedback = false;
    double sn_delay_myr = 30.0;          // Age when SNII explodes [Myr]
    double sn_delta_t_k = 3.16227766e7;  // Heating jump Delta T = 10^7.5 K
    double sn_f_th = 1.0;                // Thermal coupling efficiency f_th
    double sn_energy_per_msun_erg =
        1.736e49;                   // Chabrier IMF (6-100 Msun, 10^51 erg/SN)
    double sn_mu_ionized = 0.6;     // Mean molecular weight for hot ionized gas
    double sn_metal_yield = 0.025;  // Effective SNII metal yield (Chabrier IMF)

    // Continuous Stellar Mass Return (Leitner & Kravtsov 2011, Chabrier IMF)
    bool enable_stellar_mass_return = false;
    double stellar_mass_return_f0 = 0.046;
    double stellar_mass_return_lambda_myr = 0.276;
    double stellar_mass_return_t0_myr = 3.0;
    double stellar_mass_return_max_frac = 0.50;
    double stellar_mass_return_min_step_frac = 0.005;
    double agb_metal_yield = 0.01;

    // Time
    double max_dt_dynamical_factor = 1e-3;
    double hydro_courant_factor = 0.3;
    double gravity_accuracy_eta = 0.01;
    double a_start = 0.02;
    double a_end = 1.0;
    int max_cycles = 1000000000;
    bool individual_particle_timesteps = false;

    // Output
    std::string outputs_folder_path = "outputs";
    double save_HDF5_every_delta_a = 0.005;
    double debug_info_every_seconds = 30;

    // HPC
    int num_threads = 0;

    // Derived Parameters
    double G = 0.0;
    double cell_size = 0.0;
    double cell_volume = 0.0, omega_dm = 0.0;
    double cutoff_radius_cells = 0;
    double cutoff_radius = 0.0, cutoff_radius_squared = 0.0;
    size_t num_dm_particles = 0;
    size_t num_gas_particles = 0;
    double base_comoving_softening = 0.0;
    double mean_gas_density_code = 0.0;

    Vec3i mesh_size;
    Vec3 box_size_mpc;

    double fixed_dt = 0;
    double timebase_to_float = 0.0;
    uint64_t ti_pm_step = TimeConstants::TIMEBASE;

    // Derived unit conversions (calculated once)
    double unit_length_mpc = 0.0;    // 1 code length = X Mpc
    double unit_time_gyr = 0.0;      // 1 code time = X Gyr
    double unit_velocity_kms = 0.0;  // 1 code velocity = X km/s
    double unit_velocity_cgs = 0.0;  // 1 code velocity = X cm/s
    double unit_mass_msun = 0.0;     // 1 code mass = X Solar Masses

    // Thermodynamics
    double factor_u_to_t = 0.0;  // 1 code specific internal energy = X Kelvin
    double factor_t_to_u = 0.0;  // 1 Kelvin = X code specific internal energy
    double unit_density_cgs = 0.0;  // 1 code density = X g/cm^3
    double cooling_conversion_factor =
        0.0;  // Converts physical cooling rate (erg/g/s) to code units (du/dt)

    // Constant Parameters
    static constexpr double domain_size_1d = 1.0;
    Vec3 domain_size;
    static constexpr double density_floor = 1e-12;
    static constexpr double max_expansion_step = 0.01;
    static constexpr double omega_min = 0.25;
    static constexpr double omega_max = 10.0;
#ifdef USE_GPU
    static constexpr bool using_GPU = true;
#else
    static constexpr bool using_GPU = false;
#endif

    void load(const std::string& filename);
    void compute_derived_data();

   private:
    void init_derived_units();
};
