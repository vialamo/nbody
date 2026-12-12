#pragma once
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "math_utils.h"
#include "types.h"

struct BoundingBox {
    double min_x, min_y, min_z;
    double max_x, max_y, max_z;
};

struct BVHNode {
    int parent;
    int left_child;
    int right_child;
    int particle_idx;  // -1 if internal node

    BoundingBox bbox;

    double mass;
    double com_x, com_y, com_z;
    double max_eps;
};

namespace LBVH {

// Step 1: Compute Morton codes based on 3D positions and generate the sorting
// index map
void compute_morton_and_sort_indices(size_t num_particles,
                                     const Vec3& domain_size,
                                     const std::vector<double>& pos_x,
                                     const std::vector<double>& pos_y,
                                     const std::vector<double>& pos_z,
                                     std::vector<uint64_t>& morton_codes,
                                     std::vector<int>& sorted_indices);

// Step 2: Wire the Karras tree topology and aggregate bounding boxes/masses
// bottom-up. Note: The pos, mass, and h arrays passed here must be the newly
// sorted arrays
void build_topology_and_aggregate(
    size_t num_particles, const std::vector<double>& sorted_pos_x,
    const std::vector<double>& sorted_pos_y,
    const std::vector<double>& sorted_pos_z,
    const std::vector<double>& sorted_mass,
    const std::vector<double>* sorted_h,  // Pass nullptr for DM
    std::vector<uint64_t>& morton_codes, std::vector<BVHNode>& bvh_nodes);

void update_h_and_bboxes(size_t num_particles, const std::vector<double>& pos_x,
                         const std::vector<double>& pos_y,
                         const std::vector<double>& pos_z,
                         const std::vector<double>& h,
                         std::vector<BVHNode>& bvh_nodes);

#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp declare target
#endif
template <typename LeafOperation>
inline LeafOperation traverse(const BVHNode* bvh_nodes,
                              const double* target_pos_x,
                              const double* target_pos_y,
                              const double* target_pos_z, double px, double py,
                              double pz, double search_sq,
                              const Vec3& domain_size, LeafOperation leaf_op) {
    constexpr int MAX_STACK_SIZE = 128;
    int stack[MAX_STACK_SIZE];
    int stack_ptr = 0;
    stack[stack_ptr++] = 0;

    while (stack_ptr > 0) {
        int node_idx = stack[--stack_ptr];
        const BVHNode& node = bvh_nodes[node_idx];

        double dist_sq = min_periodic_dist_sq(px, node.bbox.min_x,
                                              node.bbox.max_x, domain_size.x) +
                         min_periodic_dist_sq(py, node.bbox.min_y,
                                              node.bbox.max_y, domain_size.y) +
                         min_periodic_dist_sq(pz, node.bbox.min_z,
                                              node.bbox.max_z, domain_size.z);

        if (dist_sq > search_sq) continue;

        if (node.particle_idx != -1) {
            int j = node.particle_idx;

            double dx =
                periodic_displacement(target_pos_x[j] - px, domain_size.x);
            double dy =
                periodic_displacement(target_pos_y[j] - py, domain_size.y);
            double dz =
                periodic_displacement(target_pos_z[j] - pz, domain_size.z);
            double r2 = dx * dx + dy * dy + dz * dz;

            leaf_op(j, dx, dy, dz, r2);
        } else {
            if (stack_ptr + 2 > MAX_STACK_SIZE) {
                printf("FATAL ERROR: LBVH traversal stack overflow\n");
                return leaf_op;
            }
            stack[stack_ptr++] = node.left_child;
            stack[stack_ptr++] = node.right_child;
        }
    }

    return leaf_op;
}

template <typename TreeVisitor>
inline TreeVisitor traverse_tree(const BVHNode* bvh_nodes,
                                 const double* target_pos_x,
                                 const double* target_pos_y,
                                 const double* target_pos_z, double px,
                                 double py, double pz, double eps_i,
                                 double search_sq, double theta_sq,
                                 const Vec3& domain_size, TreeVisitor visitor) {
    constexpr int MAX_STACK_SIZE = 128;
    int stack[MAX_STACK_SIZE];
    int stack_ptr = 0;
    stack[stack_ptr++] = 0;

    while (stack_ptr > 0) {
        int node_idx = stack[--stack_ptr];
        const BVHNode& node = bvh_nodes[node_idx];

        double dist_sq = min_periodic_dist_sq(px, node.bbox.min_x,
                                              node.bbox.max_x, domain_size.x) +
                         min_periodic_dist_sq(py, node.bbox.min_y,
                                              node.bbox.max_y, domain_size.y) +
                         min_periodic_dist_sq(pz, node.bbox.min_z,
                                              node.bbox.max_z, domain_size.z);

        if (dist_sq > search_sq) continue;

        if (node.particle_idx != -1) {
            int j = node.particle_idx;

            double dx =
                periodic_displacement(target_pos_x[j] - px, domain_size.x);
            double dy =
                periodic_displacement(target_pos_y[j] - py, domain_size.y);
            double dz =
                periodic_displacement(target_pos_z[j] - pz, domain_size.z);
            double r2 = dx * dx + dy * dy + dz * dz;

            visitor.eval_leaf(j, dx, dy, dz, r2);
        } else {
            double safe_eps = (eps_i > node.max_eps) ? eps_i : node.max_eps;

            if (theta_sq > 0.0 && dist_sq > safe_eps * safe_eps) {
                const double sx = node.bbox.max_x - node.bbox.min_x;
                const double sy = node.bbox.max_y - node.bbox.min_y;
                const double sz = node.bbox.max_z - node.bbox.min_z;
                const double half_lx = 0.5 * domain_size.x;
                const double half_ly = 0.5 * domain_size.y;
                const double half_lz = 0.5 * domain_size.z;

                // Nodes spanning >= L/2 have no unambiguous unwrapped COM
                if (sx < half_lx && sy < half_ly && sz < half_lz) {
                    double s = (sx > sy) ? sx : sy;
                    if (sz > s) s = sz;

                    const double dx =
                        periodic_displacement(node.com_x - px, domain_size.x);
                    const double dy =
                        periodic_displacement(node.com_y - py, domain_size.y);
                    const double dz =
                        periodic_displacement(node.com_z - pz, domain_size.z);
                    const double r2_com = dx * dx + dy * dy + dz * dz;

                    if (s * s < theta_sq * r2_com) {
                        const double cx =
                            0.5 * (node.bbox.min_x + node.bbox.max_x);
                        const double cy =
                            0.5 * (node.bbox.min_y + node.bbox.max_y);
                        const double cz =
                            0.5 * (node.bbox.min_z + node.bbox.max_z);

                        double max_dx = std::fabs(periodic_displacement(
                                            cx - px, domain_size.x)) +
                                        0.5 * sx;
                        double max_dy = std::fabs(periodic_displacement(
                                            cy - py, domain_size.y)) +
                                        0.5 * sy;
                        double max_dz = std::fabs(periodic_displacement(
                                            cz - pz, domain_size.z)) +
                                        0.5 * sz;
                        if (max_dx > half_lx) max_dx = half_lx;
                        if (max_dy > half_ly) max_dy = half_ly;
                        if (max_dz > half_lz) max_dz = half_lz;

                        const double max_dist_sq =
                            max_dx * max_dx + max_dy * max_dy + max_dz * max_dz;

                        // Only accept monopole if the entire node lies within
                        // search_sq; straddling nodes fall through and open
                        if (max_dist_sq < search_sq) {
                            visitor.eval_monopole(node.mass, dx, dy, dz,
                                                  r2_com);
                            continue;
                        }
                    }
                }
            }

            if (stack_ptr + 2 > MAX_STACK_SIZE) {
                printf("FATAL ERROR: LBVH traversal stack overflow\n");
                return visitor;
            }
            stack[stack_ptr++] = node.left_child;
            stack[stack_ptr++] = node.right_child;
        }
    }

    return visitor;
}
#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp end declare target
#endif

class Workspace {
   public:
#ifdef USE_GPU
    size_t current_padded_capacity = 0;
    uint64_t* d_padded_morton = nullptr;
    int* d_padded_indices = nullptr;

    size_t current_flags_capacity = 0;
    int* d_atomic_flags = nullptr;
#endif

    Workspace() = default;
    ~Workspace();

    Workspace(const Workspace&) = delete;
    Workspace& operator=(const Workspace&) = delete;
};

// Unified pointer-based builders (GPU when USE_GPU is defined, CPU otherwise)
void compute_morton_and_sort_indices(Workspace& workspace, size_t num_particles,
                                     const Vec3& domain_size,
                                     const double* pos_x, const double* pos_y,
                                     const double* pos_z,
                                     uint64_t* morton_codes,
                                     int* sorted_indices);

void build_topology_and_aggregate(
    Workspace& workspace, size_t num_particles, const double* sorted_pos_x,
    const double* sorted_pos_y, const double* sorted_pos_z,
    const double* sorted_mass, const double* sorted_eps,
    const uint64_t* morton_codes, BVHNode* bvh_nodes);
}  // namespace LBVH
