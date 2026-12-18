#pragma once
#include <Eigen/Dense>

struct Vec3;
struct Config;
struct SymMatrix3d;

namespace Reconstruction {

struct FluidStateArrays {
    const double* pos_x;
    const double* pos_y;
    const double* pos_z;
    const double* vel_x;
    const double* vel_y;
    const double* vel_z;
    const double* mass;
    const double* rho;
    const double* pressure;
    const double* h;
    const double* cond_num;
    const double* omega;
#ifdef USE_DUAL_METRIC_MFM
    const double* stencil_quality = nullptr;
#endif
};

struct ParticleState {
    Eigen::Vector3d pos;  // Comoving position
    Eigen::Vector3d vel;  // Comoving velocity
    double mass;
    double rho;       // Comoving density
    double pressure;  // Comoving pressure
    double h;         // Comoving smoothing length
    double omega = 1.0;
};

// Represents the comoving spatial gradients for a single particle
struct ParticleGradients {
    Eigen::Vector3d grad_rho;
    Eigen::Vector3d grad_p;
    Eigen::Vector3d grad_vx;
    Eigen::Vector3d grad_vy;
    Eigen::Vector3d grad_vz;
    bool ill_conditioned;
};

// The extrapolated states between particle i and j
struct ReconstructedFace {
    double rho_L, rho_R;       // Left (i) and Right (j) densities
    double p_L, p_R;           // Left (i) and Right (j) pressures
    Eigen::Vector3d v_L, v_R;  // Left (i) and Right (j) velocities

    Eigen::Vector3d
        n;  // Unit normal vector pointing from i to j [Dimensionless]
    Eigen::Vector3d area_vec;  // The un-normalized Face Area vector
    double r;       // Comoving distance between particles [Code Length]
    bool is_valid;  // False if face area is degenerate
    bool used_sph_fallback;  // Diagnostic flag
};

struct NeighborInfo {
    int index;
    double dx;
    double dy;
    double dz;
    double r;
};

// Computes spatial gradients using least-squares matrix inversion
ParticleGradients compute_single_particle_gradients(
    size_t i,                             // The central particle index
    const NeighborInfo* neighbors,        // Flat array of neighbor indices
    size_t num_neighbors,                 // Number of neighbors
    const FluidStateArrays& system_data,  // Pointers to global SoA
    const SymMatrix3d& B, bool ill_conditioned, const Config& config);

// Extrapolates particle states to the face using spatial gradients
ReconstructedFace compute_face_reconstruction(
    const ParticleState& p_i, const ParticleGradients& grad_i,
    const ParticleState& p_j, const ParticleGradients& grad_j,
    const SymMatrix3d& B_matrix_i, const SymMatrix3d& B_matrix_j,
    const Eigen::Vector3d& dx_vec, double r2, const Config& config,
    double pressure_floor);

}  // namespace Reconstruction
