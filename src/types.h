#pragma once

#include <Eigen/Dense>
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
    size_t x, y, z;
};

struct SymMatrix3d {
    double xx = 0.0, yy = 0.0, zz = 0.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;

    static constexpr SymMatrix3d Zero() noexcept { return {}; }

    static constexpr SymMatrix3d ScaledIdentity(double s) noexcept {
        return {s, s, s, 0.0, 0.0, 0.0};
    }

    static constexpr SymMatrix3d Identity() noexcept {
        return ScaledIdentity(1.0);
    }

    constexpr void setZero() noexcept { xx = yy = zz = xy = xz = yz = 0.0; }

    constexpr double trace() const noexcept { return xx + yy + zz; }

    constexpr double frobenius_norm_sq() const noexcept {
        return xx * xx + yy * yy + zz * zz +
               2.0 * (xy * xy + xz * xz + yz * yz);
    }

    // Rank-1 outer product accumulation: this += weight * (d * d^T)
    constexpr void add_outer_product(double dx, double dy, double dz,
                                     double weight) noexcept {
        const double wx = weight * dx;
        const double wy = weight * dy;
        const double wz = weight * dz;
        xx += wx * dx;
        yy += wy * dy;
        zz += wz * dz;
        xy += wx * dy;
        xz += wx * dz;
        yz += wy * dz;
    }

    // Direct symmetric synthesis of Q * diag(evals) * Q^T (6 unique entries)
    static inline SymMatrix3d from_spectral(
        const Eigen::Matrix3d& Q, const Eigen::Vector3d& evals) noexcept {
        const double q00 = Q(0, 0), q01 = Q(0, 1), q02 = Q(0, 2);
        const double q10 = Q(1, 0), q11 = Q(1, 1), q12 = Q(1, 2);
        const double q20 = Q(2, 0), q21 = Q(2, 1), q22 = Q(2, 2);

        const double w00 = evals(0) * q00, w01 = evals(1) * q01,
                     w02 = evals(2) * q02;
        const double w10 = evals(0) * q10, w11 = evals(1) * q11,
                     w12 = evals(2) * q12;
        const double w20 = evals(0) * q20, w21 = evals(1) * q21,
                     w22 = evals(2) * q22;

        return {w00 * q00 + w01 * q01 + w02 * q02,
                w10 * q10 + w11 * q11 + w12 * q12,
                w20 * q20 + w21 * q21 + w22 * q22,
                w00 * q10 + w01 * q11 + w02 * q12,
                w00 * q20 + w01 * q21 + w02 * q22,
                w10 * q20 + w11 * q21 + w12 * q22};
    }

    static constexpr SymMatrix3d linear_combination(
        double a, const SymMatrix3d& A, double b,
        const SymMatrix3d& B) noexcept {
        return {a * A.xx + b * B.xx, a * A.yy + b * B.yy, a * A.zz + b * B.zz,
                a * A.xy + b * B.xy, a * A.xz + b * B.xz, a * A.yz + b * B.yz};
    }

    static SymMatrix3d from_eigen(const Eigen::Matrix3d& M) noexcept {
        return {M(0, 0),
                M(1, 1),
                M(2, 2),
                0.5 * (M(0, 1) + M(1, 0)),
                0.5 * (M(0, 2) + M(2, 0)),
                0.5 * (M(1, 2) + M(2, 1))};
    }

    Eigen::Matrix3d to_eigen() const noexcept {
        Eigen::Matrix3d M;
        M << xx, xy, xz, xy, yy, yz, xz, yz, zz;
        return M;
    }

    constexpr SymMatrix3d operator*(double s) const noexcept {
        return {xx * s, yy * s, zz * s, xy * s, xz * s, yz * s};
    }

    constexpr SymMatrix3d& operator*=(double s) noexcept {
        xx *= s;
        yy *= s;
        zz *= s;
        xy *= s;
        xz *= s;
        yz *= s;
        return *this;
    }

    inline Eigen::Vector3d operator*(const Eigen::Vector3d& v) const noexcept {
        return {xx * v.x() + xy * v.y() + xz * v.z(),
                xy * v.x() + yy * v.y() + yz * v.z(),
                xz * v.x() + yz * v.y() + zz * v.z()};
    }

    constexpr double operator()(int r, int c) const noexcept {
        if (r == c) return (r == 0) ? xx : ((r == 1) ? yy : zz);
        if ((r == 0 && c == 1) || (r == 1 && c == 0)) return xy;
        if ((r == 0 && c == 2) || (r == 2 && c == 0)) return xz;
        return yz;
    }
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
