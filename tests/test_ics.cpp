#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "config.h"
#include "constants.h"
#include "cooling.h"
#include "ics.h"
#include "thermodynamics.h"

// ---------------------------------------------------------------------
// Thermodynamics & Initial Conditions Tests
// ---------------------------------------------------------------------
TEST_CASE("Initial internal energy scales correctly with code units",
          "[hydro][thermodynamics][units]") {
    Config config;
    config.gamma = 5.0 / 3.0;
    config.primordial_mu = 1.22;
    config.box_size_mpc_1d = 1.0;

    // Let the config initialize its derived units naturally
    config.compute_derived_data();

    double T_kelvin = 50.0;
    double a = 1.0;

    SECTION("Halving the velocity unit quadruples the resulting code energy") {
        // Get the base energy using the default box size (default velocity
        // unit)
        double u_code_base =
            Thermodynamics::get_internal_energy_from_temp(T_kelvin, a, config);

        // To safely halve the velocity unit, we halve the box_size_mpc.
        // As seen in init_derived_units, unit_velocity_kms scales linearly with
        // unit_length_mpc, which scales linearly with box_size_mpc
        config.box_size_mpc_1d /= 2.0;

        // Force the Config to rebuild the thermodynamics
        config.compute_derived_data();

        // Calculate the new energy
        double u_code_half_v =
            Thermodynamics::get_internal_energy_from_temp(T_kelvin, a, config);

        // Because V is squared in the denominator of the conversion,
        // halving V (via the box size) must exactly quadruple the code energy.
        REQUIRE(u_code_half_v == Catch::Approx(u_code_base * 4.0));
    }

    SECTION("Expected mathematical output is physically accurate") {
        double u_code =
            Thermodynamics::get_internal_energy_from_temp(T_kelvin, a, config);

        // Calculate the exact physical specific internal energy (in erg/g)
        double u_phys_cgs =
            (Constants::K_B_CGS * T_kelvin) /
            ((config.gamma - 1.0) * config.primordial_mu * Constants::M_P_CGS);

        // Read the EXACT velocity unit the config actually generated
        double v_unit_cgs = config.unit_velocity_kms * 1.0e5;

        // Compute the dynamic expected answer
        double expected_u_code = u_phys_cgs / (v_unit_cgs * v_unit_cgs);

        REQUIRE(u_code == Catch::Approx(expected_u_code).margin(1e-13));
    }
}

TEST_CASE("initialize_state produces physically sound macro-states",
          "[ics][system]") {
    Config config;
    config.mesh_size_1d = 32;
    config.num_dm_particles_1d = 32;
    config.num_gas_particles_1d = 32;
    config.box_size_mpc_1d = 100.0;
    config.omega_m = 0.3;
    config.omega_baryon = 0.048;
    config.omega_lambda = 0.7;
    config.hubble_h = 0.7;
    config.a_start = 0.02;
    config.sigma_8 = 0.81;
    config.seed = 42;
    config.use_pm = true;
    config.use_pp = false;
    config.use_glass = false;
    config.compute_derived_data();

    SimState state(config);
    Ics::initialize_state(state, config);

    SECTION("Conservation of Mass") {
        const double conf_total_dm_mass =
            (config.omega_m - config.omega_baryon) / config.omega_m;
        const double conf_total_gas_mass =
            config.omega_baryon / config.omega_m;

        double total_dm_mass = 0.0;
        const size_t n_active_dm = state.dm.get_num_active();
        for (size_t k = 0; k < n_active_dm; ++k) {
            size_t i = state.dm.active_indices[k];
            total_dm_mass += state.dm.mass[i];
        }

        double total_gas_mass = 0.0;
        const size_t n_active_gas = state.gas.get_num_active();
        for (size_t k = 0; k < n_active_gas; ++k) {
            size_t i = state.gas.active_indices[k];
            total_gas_mass += state.gas.mass[i];
        }

        REQUIRE(total_dm_mass ==
                Catch::Approx(conf_total_dm_mass).margin(1e-8));
        REQUIRE(total_gas_mass ==
                Catch::Approx(conf_total_gas_mass).margin(1e-8));
        REQUIRE(total_dm_mass + total_gas_mass ==
                Catch::Approx(1.0).margin(1e-8));
    }

    SECTION("Conservation of Momentum") {
        double p_dm_x = 0.0, p_dm_y = 0.0, p_dm_z = 0.0;
        const size_t n_active_dm = state.dm.get_num_active();
        for (size_t k = 0; k < n_active_dm; ++k) {
            size_t i = state.dm.active_indices[k];
            p_dm_x += state.dm.mass[i] * state.dm.vel_x[i];
            p_dm_y += state.dm.mass[i] * state.dm.vel_y[i];
            p_dm_z += state.dm.mass[i] * state.dm.vel_z[i];
        }

        double p_gas_x = 0.0, p_gas_y = 0.0, p_gas_z = 0.0;
        const size_t n_active_gas = state.gas.get_num_active();
        for (size_t k = 0; k < n_active_gas; ++k) {
            size_t i = state.gas.active_indices[k];
            p_gas_x += state.gas.mass[i] * state.gas.vel_x[i];
            p_gas_y += state.gas.mass[i] * state.gas.vel_y[i];
            p_gas_z += state.gas.mass[i] * state.gas.vel_z[i];
        }

        REQUIRE(std::abs(p_dm_x) < 1e-10);
        REQUIRE(std::abs(p_dm_y) < 1e-10);
        REQUIRE(std::abs(p_dm_z) < 1e-10);
        REQUIRE(std::abs(p_gas_x) < 1e-10);
        REQUIRE(std::abs(p_gas_y) < 1e-10);
        REQUIRE(std::abs(p_gas_z) < 1e-10);
    }

    SECTION("Velocities are mathematically bound to cosmic expansion") {
        double max_v_dm = 0.0;
        double sum_v2_dm_x = 0.0;

        const size_t n_active_dm = state.dm.get_num_active();
        for (size_t k = 0; k < n_active_dm; ++k) {
            size_t i = state.dm.active_indices[k];
            const double vx = state.dm.vel_x[i];
            max_v_dm = std::max(max_v_dm, std::abs(vx));
            sum_v2_dm_x += vx * vx;
        }

        const double rms_v_dm_x =
            std::sqrt(sum_v2_dm_x / static_cast<double>(n_active_dm));

        // At a=0.02 in a 100 Mpc box, 1D RMS velocity is ~0.22 code units,
        // while 2LPT constructive peak alignment pushes max_v_dm to ~0.9-1.8
        REQUIRE(rms_v_dm_x > 0.10);
        REQUIRE(rms_v_dm_x < 0.45);
        REQUIRE(max_v_dm > 0.35);
        REQUIRE(max_v_dm < 2.50);
    }
}

TEST_CASE("2LPT field amplitudes obey exact linear + quadratic sigma_8 scaling",
          "[ics][cosmology]") {
    Config config;
    config.mesh_size_1d = 32;
    config.box_size_mpc_1d = 100.0;
    config.omega_m = 0.3;
    config.omega_lambda = 0.7;
    config.hubble_h = 0.7;
    config.spectral_index = 0.96;
    config.seed = 42;
    config.compute_derived_data();

    const double start_a = 0.02;

    // Evaluate at s, 2s, 3s: for f(alpha) = alpha * d1 + alpha^2 * d2,
    // f(3) == 3 * f(2) - 3 * f(1) holds identically cell-by-cell.
    config.sigma_8 = 0.4;
    Ics::ZeldovichField zf_1 = Ics::compute_zeldovich_field(start_a, config);

    config.sigma_8 = 0.8;
    Ics::ZeldovichField zf_2 = Ics::compute_zeldovich_field(start_a, config);

    config.sigma_8 = 1.2;
    Ics::ZeldovichField zf_3 = Ics::compute_zeldovich_field(start_a, config);

    const size_t M3 = static_cast<size_t>(config.mesh_size.x) *
                      config.mesh_size.y * config.mesh_size.z;

    double sum_d1_sq = 0.0;
    double sum_d2_sq = 0.0;

    for (size_t i = 0; i < M3; ++i) {
        REQUIRE(zf_3.dx[i] ==
                Catch::Approx(3.0 * zf_2.dx[i] - 3.0 * zf_1.dx[i])
                    .margin(1e-12));
        REQUIRE(zf_3.dy[i] ==
                Catch::Approx(3.0 * zf_2.dy[i] - 3.0 * zf_1.dy[i])
                    .margin(1e-12));
        REQUIRE(zf_3.dz[i] ==
                Catch::Approx(3.0 * zf_2.dz[i] - 3.0 * zf_1.dz[i])
                    .margin(1e-12));

        REQUIRE(zf_3.vel_dx[i] ==
                Catch::Approx(3.0 * zf_2.vel_dx[i] - 3.0 * zf_1.vel_dx[i])
                    .margin(1e-12));
        REQUIRE(zf_3.vel_dy[i] ==
                Catch::Approx(3.0 * zf_2.vel_dy[i] - 3.0 * zf_1.vel_dy[i])
                    .margin(1e-12));
        REQUIRE(zf_3.vel_dz[i] ==
                Catch::Approx(3.0 * zf_2.vel_dz[i] - 3.0 * zf_1.vel_dz[i])
                    .margin(1e-12));

        // Isolate 1LPT and 2LPT components at sigma_8 = 0.4
        const double d1_x = 2.0 * zf_1.dx[i] - 0.5 * zf_2.dx[i];
        const double d2_x = 0.5 * zf_2.dx[i] - zf_1.dx[i];
        sum_d1_sq += d1_x * d1_x;
        sum_d2_sq += d2_x * d2_x;
    }

    // Confirm 2LPT term is active (non-zero) yet perturbative at a = 0.02
    const double rms_ratio = std::sqrt(sum_d2_sq / sum_d1_sq);
    REQUIRE(rms_ratio > 1e-3);
    REQUIRE(rms_ratio < 0.20);
}

TEST_CASE("Peculiar velocities obey decoupled 2LPT order-by-order kinematics",
          "[ics][kinematics]") {
    Config config;
    config.mesh_size_1d = 16;
    config.num_dm_particles_1d = 16;
    config.num_gas_particles_1d = 0;
    config.box_size_mpc_1d = 100.0;
    config.omega_m = 0.3;
    config.omega_baryon = 0.048;
    config.omega_lambda = 0.7;
    config.hubble_h = 0.7;
    config.a_start = 0.02;
    config.seed = 123;
    config.use_glass = false;
    config.compute_derived_data();

    // Run at sigma_8 = s and 2s so each particle's 1LPT and 2LPT contributions
    // at fixed Lagrangian lattice site q_i can be separated algebraically.
    config.sigma_8 = 0.5;
    SimState state_1(config);
    Ics::initialize_state(state_1, config);
    Ics::ZeldovichField zf =
        Ics::compute_zeldovich_field(config.a_start, config);

    config.sigma_8 = 1.0;
    SimState state_2(config);
    Ics::initialize_state(state_2, config);

    const double H = state_1.hubble_param;
    const int N = config.num_dm_particles_1d;
    const double spacing = config.domain_size_1d / N;

    auto min_image = [](double delta, double L) {
        if (delta > 0.5 * L) delta -= L;
        if (delta < -0.5 * L) delta += L;
        return delta;
    };

    double max_abs_d2 = 0.0;
    size_t idx = 0;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            for (int k = 0; k < N; ++k, ++idx) {
                const double qx = (i + 0.5) * spacing;
                const double qy = (j + 0.5) * spacing;
                const double qz = (k + 0.5) * spacing;

                const double dx_1 = min_image(state_1.dm.pos_x[idx] - qx,
                                              config.domain_size.x);
                const double dx_2 = min_image(state_2.dm.pos_x[idx] - qx,
                                              config.domain_size.x);
                const double dy_1 = min_image(state_1.dm.pos_y[idx] - qy,
                                              config.domain_size.y);
                const double dy_2 = min_image(state_2.dm.pos_y[idx] - qy,
                                              config.domain_size.y);
                const double dz_1 = min_image(state_1.dm.pos_z[idx] - qz,
                                              config.domain_size.z);
                const double dz_2 = min_image(state_2.dm.pos_z[idx] - qz,
                                              config.domain_size.z);

                const double d1_x = 2.0 * dx_1 - 0.5 * dx_2;
                const double d2_x = 0.5 * dx_2 - dx_1;
                const double d1_y = 2.0 * dy_1 - 0.5 * dy_2;
                const double d2_y = 0.5 * dy_2 - dy_1;
                const double d1_z = 2.0 * dz_1 - 0.5 * dz_2;
                const double d2_z = 0.5 * dz_2 - dz_1;

                const double v1_x =
                    2.0 * state_1.dm.vel_x[idx] - 0.5 * state_2.dm.vel_x[idx];
                const double v2_x =
                    0.5 * state_2.dm.vel_x[idx] - state_1.dm.vel_x[idx];
                const double v1_y =
                    2.0 * state_1.dm.vel_y[idx] - 0.5 * state_2.dm.vel_y[idx];
                const double v2_y =
                    0.5 * state_2.dm.vel_y[idx] - state_1.dm.vel_y[idx];
                const double v1_z =
                    2.0 * state_1.dm.vel_z[idx] - 0.5 * state_2.dm.vel_z[idx];
                const double v2_z =
                    0.5 * state_2.dm.vel_z[idx] - state_1.dm.vel_z[idx];

                max_abs_d2 = std::max(max_abs_d2, std::abs(d2_x));

                // 1st order obeys v^(1) = H * f1 * d^(1);
                // 2nd order obeys v^(2) = H * f2 * d^(2) (with f2 ~ 2 * f1)
                REQUIRE(v1_x ==
                        Catch::Approx(H * zf.f * d1_x).margin(1e-11));
                REQUIRE(v2_x ==
                        Catch::Approx(H * zf.f2 * d2_x).margin(1e-11));
                REQUIRE(v1_y ==
                        Catch::Approx(H * zf.f * d1_y).margin(1e-11));
                REQUIRE(v2_y ==
                        Catch::Approx(H * zf.f2 * d2_y).margin(1e-11));
                REQUIRE(v1_z ==
                        Catch::Approx(H * zf.f * d1_z).margin(1e-11));
                REQUIRE(v2_z ==
                        Catch::Approx(H * zf.f2 * d2_z).margin(1e-11));
            }
        }
    }

    REQUIRE(max_abs_d2 > 1e-5);
    REQUIRE(zf.f2 > 1.9 * zf.f);
}

TEST_CASE("Zeldovich field has zero mean (k=0 mode is dead)",
          "[ics][math]") {
    Config config;
    config.mesh_size_1d = 32;
    config.box_size_mpc_1d = 100.0;
    config.omega_m = 0.3;
    config.omega_lambda = 0.7;
    config.hubble_h = 0.7;
    config.sigma_8 = 0.81;
    config.spectral_index = 0.96;
    config.seed = 42;
    config.compute_derived_data();

    Ics::ZeldovichField zf = Ics::compute_zeldovich_field(0.02, config);

    double sum_dx = 0.0, sum_dy = 0.0, sum_dz = 0.0;
    int M3 = config.mesh_size.x * config.mesh_size.y * config.mesh_size.z;

    for (int i = 0; i < M3; ++i) {
        sum_dx += zf.dx[i];
        sum_dy += zf.dy[i];
        sum_dz += zf.dz[i];
    }

    // The average displacement of the entire universe must be zero
    REQUIRE(std::abs(sum_dx / M3) < 1e-14);
    REQUIRE(std::abs(sum_dy / M3) < 1e-14);
    REQUIRE(std::abs(sum_dz / M3) < 1e-14);
}
