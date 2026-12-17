#pragma once

#include <cstdint>

namespace TimeConstants {
constexpr int MAX_TIMESTEP_BIN_DEPTH = 30;
constexpr uint64_t TIMEBASE = 1ULL << MAX_TIMESTEP_BIN_DEPTH;
constexpr int MAX_NGB_TIME_FACTOR = 4;
}  // namespace TimeConstants

struct Vec3 {
    double x, y, z;
};

struct Vec3i {
    int x, y, z;
};

struct KickWork {
    double grav_work = 0.0;
    double exp_work = 0.0;
    double def_energy = 0.0;
    double entropy_energy = 0.0;
    double injected_energy = 0.0;
};

struct CIC_Data {
    int ix, iy, iz;
    // 8 weights for the 8 corners of a 3D cube
    double w000, w100, w010, w110, w001, w101, w011, w111;
};

struct TimestepInfo {
    uint64_t ti_macro;
    double dt_macro;
    double dt_hydro;
    double dt_grav;
    double dt_cool;
};

struct EnergyBudget {
    double radiated = 0.0;
    double photoheated = 0.0;
    double gravitational_work = 0.0;
    double expansion_work = 0.0;
    double def_switch = 0.0;
    double entropy_switch = 0.0;
    double floor_injection = 0.0;
    double sf_ke_transfer = 0.0;      // KE moved from gas (-) to stars (+)
    double sf_thermal_loss = 0.0;     // Thermal energy (m * u) removed from gas
    double sn_feedback_energy = 0.0;  // Thermal energy injected by SNII

    // Allow addition of deltas
    EnergyBudget& operator+=(const EnergyBudget& rhs) {
        radiated += rhs.radiated;
        photoheated += rhs.photoheated;
        gravitational_work += rhs.gravitational_work;
        expansion_work += rhs.expansion_work;
        def_switch += rhs.def_switch;
        entropy_switch += rhs.entropy_switch;
        floor_injection += rhs.floor_injection;
        sf_ke_transfer += rhs.sf_ke_transfer;
        sf_thermal_loss += rhs.sf_thermal_loss;
        sn_feedback_energy += rhs.sn_feedback_energy;
        return *this;
    }
};

struct ParticleView {
    size_t num_particles;
    uint64_t ti_global_time;

    double* pos_x;
    double* pos_y;
    double* pos_z;

    double* vel_x;
    double* vel_y;
    double* vel_z;

    const double* acc_x;
    const double* acc_y;
    const double* acc_z;
    const double* mass;

    const uint64_t* ti_step;
    uint64_t* ti_current;
    const uint64_t* ti_end;

    EnergyBudget* budget;
};

struct ConstParticleView {
    size_t num_particles;
    uint64_t ti_global_time;

    const double* pos_x;
    const double* pos_y;
    const double* pos_z;

    const double* vel_x;
    const double* vel_y;
    const double* vel_z;

    const double* acc_x;
    const double* acc_y;
    const double* acc_z;
    const double* mass;

    const uint64_t* ti_step;
    const uint64_t* ti_current;
    const uint64_t* ti_end;

    const EnergyBudget* budget;
};
