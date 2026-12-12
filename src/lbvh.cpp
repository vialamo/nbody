#define ENABLE_GPU_TARGET

#include "lbvh.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

#include "math_utils.h"
#include "types.h"
#include "utils.h"

namespace LBVH {

namespace {

void compute_morton_and_sort_indices_cpu(
    size_t num_particles, const Vec3& domain_size, const double* pos_x,
    const double* pos_y, const double* pos_z, uint64_t* morton_codes,
    int* sorted_indices) {
    if (num_particles == 0) return;

    double inv_domain_x = 1.0 / domain_size.x;
    double inv_domain_y = 1.0 / domain_size.y;
    double inv_domain_z = 1.0 / domain_size.z;
    double bound = 2097152.0;
    constexpr uint32_t ubound = 2097151u;

#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_particles; ++i) {
        uint32_t x = static_cast<uint32_t>(
            fmod(pos_x[i] * inv_domain_x + 1.0, 1.0) * bound);
        if (x > ubound) x = ubound;
        uint32_t y = static_cast<uint32_t>(
            fmod(pos_y[i] * inv_domain_y + 1.0, 1.0) * bound);
        if (y > ubound) y = ubound;
        uint32_t z = static_cast<uint32_t>(
            fmod(pos_z[i] * inv_domain_z + 1.0, 1.0) * bound);
        if (z > ubound) z = ubound;
        morton_codes[i] = morton3D(x, y, z);
    }

    std::iota(sorted_indices, sorted_indices + num_particles, 0);
    std::sort(sorted_indices, sorted_indices + num_particles,
              [&](int a, int b) {
                  if (morton_codes[a] != morton_codes[b]) {
                      return morton_codes[a] < morton_codes[b];
                  }
                  return a < b;
              });

    std::vector<uint64_t> sorted_morton(num_particles);
    for (size_t i = 0; i < num_particles; ++i) {
        sorted_morton[i] = morton_codes[sorted_indices[i]];
    }
    std::copy(sorted_morton.begin(), sorted_morton.end(), morton_codes);
}

void build_topology_and_aggregate_cpu(
    size_t num_particles, const double* sorted_pos_x,
    const double* sorted_pos_y, const double* sorted_pos_z,
    const double* sorted_mass, const double* sorted_h, const double* sorted_eps,
    const uint64_t* morton_codes, BVHNode* bvh_nodes) {
    if (num_particles == 0) return;
    const int n = static_cast<int>(num_particles);

    auto delta = [&](int i, int j) -> int {
        if (j < 0 || j >= n) return -1;
        uint64_t code_i = morton_codes[i];
        uint64_t code_j = morton_codes[j];
        if (code_i == code_j) {
            return 64 + __builtin_clzll(static_cast<unsigned long long>(i ^ j));
        }
        return __builtin_clzll(code_i ^ code_j);
    };

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        bvh_nodes[leaf_idx].particle_idx = i;
        bvh_nodes[leaf_idx].left_child = -1;
        bvh_nodes[leaf_idx].right_child = -1;
    }

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n - 1; ++i) {
        int d = (delta(i, i + 1) - delta(i, i - 1)) > 0 ? 1 : -1;
        int delta_min = delta(i, i - d);
        int l_max = 2;
        while (delta(i, i + l_max * d) > delta_min) l_max *= 2;

        int l = 0;
        for (int t = l_max / 2; t >= 1; t /= 2) {
            if (delta(i, i + (l + t) * d) > delta_min) l += t;
        }
        int j = i + l * d;

        int delta_node = delta(i, j);
        int s = 0;
        int t = l;
        do {
            t = (t + 1) >> 1;
            if (s + t < l && delta(i, i + (s + t) * d) > delta_node) s += t;
        } while (t > 1);

        int split = i + s * d + std::min(d, 0);
        int min_idx = std::min(i, j);
        int max_idx = std::max(i, j);

        int left_child = (min_idx == split) ? (n - 1 + split) : split;
        int right_child =
            (max_idx == split + 1) ? (n - 1 + split + 1) : (split + 1);

        bvh_nodes[i].left_child = left_child;
        bvh_nodes[i].right_child = right_child;
        bvh_nodes[i].particle_idx = -1;
        bvh_nodes[left_child].parent = i;
        bvh_nodes[right_child].parent = i;
    }

    bvh_nodes[0].parent = -1;

    std::vector<int> atomic_flags(n - 1, 0);

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        double px = sorted_pos_x[i], py = sorted_pos_y[i], pz = sorted_pos_z[i];
        double radius = (sorted_h != nullptr) ? sorted_h[i] : 0.0;

        bvh_nodes[leaf_idx].bbox.min_x = px - radius;
        bvh_nodes[leaf_idx].bbox.max_x = px + radius;
        bvh_nodes[leaf_idx].bbox.min_y = py - radius;
        bvh_nodes[leaf_idx].bbox.max_y = py + radius;
        bvh_nodes[leaf_idx].bbox.min_z = pz - radius;
        bvh_nodes[leaf_idx].bbox.max_z = pz + radius;

        bvh_nodes[leaf_idx].mass = sorted_mass[i];
        bvh_nodes[leaf_idx].com_x = px * sorted_mass[i];
        bvh_nodes[leaf_idx].com_y = py * sorted_mass[i];
        bvh_nodes[leaf_idx].com_z = pz * sorted_mass[i];
        bvh_nodes[leaf_idx].max_eps =
            (sorted_eps != nullptr) ? sorted_eps[i] : 0.0;

        int curr = bvh_nodes[leaf_idx].parent;
        while (curr != -1) {
#pragma omp flush
            int old_flag;
#pragma omp atomic capture
            old_flag = atomic_flags[curr]++;

            if (old_flag == 0) break;

#pragma omp flush
            int left = bvh_nodes[curr].left_child;
            int right = bvh_nodes[curr].right_child;

            bvh_nodes[curr].bbox.min_x = std::min(bvh_nodes[left].bbox.min_x,
                                                  bvh_nodes[right].bbox.min_x);
            bvh_nodes[curr].bbox.max_x = std::max(bvh_nodes[left].bbox.max_x,
                                                  bvh_nodes[right].bbox.max_x);
            bvh_nodes[curr].bbox.min_y = std::min(bvh_nodes[left].bbox.min_y,
                                                  bvh_nodes[right].bbox.min_y);
            bvh_nodes[curr].bbox.max_y = std::max(bvh_nodes[left].bbox.max_y,
                                                  bvh_nodes[right].bbox.max_y);
            bvh_nodes[curr].bbox.min_z = std::min(bvh_nodes[left].bbox.min_z,
                                                  bvh_nodes[right].bbox.min_z);
            bvh_nodes[curr].bbox.max_z = std::max(bvh_nodes[left].bbox.max_z,
                                                  bvh_nodes[right].bbox.max_z);

            bvh_nodes[curr].mass = bvh_nodes[left].mass + bvh_nodes[right].mass;
            bvh_nodes[curr].com_x =
                bvh_nodes[left].com_x + bvh_nodes[right].com_x;
            bvh_nodes[curr].com_y =
                bvh_nodes[left].com_y + bvh_nodes[right].com_y;
            bvh_nodes[curr].com_z =
                bvh_nodes[left].com_z + bvh_nodes[right].com_z;
            bvh_nodes[curr].max_eps =
                std::max(bvh_nodes[left].max_eps, bvh_nodes[right].max_eps);

            curr = bvh_nodes[curr].parent;
        }
    }

#pragma omp parallel for schedule(static)
    for (int i = 0; i < 2 * n - 1; ++i) {
        if (bvh_nodes[i].mass > 0.0) {
            bvh_nodes[i].com_x /= bvh_nodes[i].mass;
            bvh_nodes[i].com_y /= bvh_nodes[i].mass;
            bvh_nodes[i].com_z /= bvh_nodes[i].mass;
        }
    }
}

}  // namespace

void compute_morton_and_sort_indices(size_t num_particles,
                                     const Vec3& domain_size,
                                     const std::vector<double>& pos_x,
                                     const std::vector<double>& pos_y,
                                     const std::vector<double>& pos_z,
                                     std::vector<uint64_t>& morton_codes,
                                     std::vector<int>& sorted_indices) {
    if (num_particles == 0) return;
    morton_codes.resize(num_particles);
    sorted_indices.resize(num_particles);
    compute_morton_and_sort_indices_cpu(
        num_particles, domain_size, pos_x.data(), pos_y.data(), pos_z.data(),
        morton_codes.data(), sorted_indices.data());
}

void build_topology_and_aggregate(size_t num_particles,
                                  const std::vector<double>& sorted_pos_x,
                                  const std::vector<double>& sorted_pos_y,
                                  const std::vector<double>& sorted_pos_z,
                                  const std::vector<double>& sorted_mass,
                                  const std::vector<double>* sorted_h,
                                  std::vector<uint64_t>& morton_codes,
                                  std::vector<BVHNode>& bvh_nodes) {
    if (num_particles == 0) return;
    bvh_nodes.resize(2 * num_particles - 1);
    build_topology_and_aggregate_cpu(
        num_particles, sorted_pos_x.data(), sorted_pos_y.data(),
        sorted_pos_z.data(), sorted_mass.data(),
        sorted_h ? sorted_h->data() : nullptr, nullptr, morton_codes.data(),
        bvh_nodes.data());
}

void update_h_and_bboxes(size_t num_particles, const std::vector<double>& pos_x,
                         const std::vector<double>& pos_y,
                         const std::vector<double>& pos_z,
                         const std::vector<double>& h,
                         std::vector<BVHNode>& bvh_nodes) {
    if (num_particles == 0) return;
    const int n = static_cast<int>(num_particles);
    std::vector<int> atomic_flags(n - 1, 0);

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        double px = pos_x[i], py = pos_y[i], pz = pos_z[i];
        double radius = h[i];

        // Update the Leaf
        bvh_nodes[leaf_idx].bbox.min_x = px - radius;
        bvh_nodes[leaf_idx].bbox.max_x = px + radius;
        bvh_nodes[leaf_idx].bbox.min_y = py - radius;
        bvh_nodes[leaf_idx].bbox.max_y = py + radius;
        bvh_nodes[leaf_idx].bbox.min_z = pz - radius;
        bvh_nodes[leaf_idx].bbox.max_z = pz + radius;

        // Walk up the tree
        int curr = bvh_nodes[leaf_idx].parent;
        while (curr != -1) {
#pragma omp flush
            int old_flag;
#pragma omp atomic capture
            old_flag = atomic_flags[curr]++;

            if (old_flag == 0) {
                // First thread to arrive. The other child isn't ready yet
                break;
            }

            // Second thread to arrive. Both children are ready. Compute parent
#pragma omp flush
            int left = bvh_nodes[curr].left_child;
            int right = bvh_nodes[curr].right_child;

            bvh_nodes[curr].bbox.min_x = std::min(bvh_nodes[left].bbox.min_x,
                                                  bvh_nodes[right].bbox.min_x);
            bvh_nodes[curr].bbox.max_x = std::max(bvh_nodes[left].bbox.max_x,
                                                  bvh_nodes[right].bbox.max_x);
            bvh_nodes[curr].bbox.min_y = std::min(bvh_nodes[left].bbox.min_y,
                                                  bvh_nodes[right].bbox.min_y);
            bvh_nodes[curr].bbox.max_y = std::max(bvh_nodes[left].bbox.max_y,
                                                  bvh_nodes[right].bbox.max_y);
            bvh_nodes[curr].bbox.min_z = std::min(bvh_nodes[left].bbox.min_z,
                                                  bvh_nodes[right].bbox.min_z);
            bvh_nodes[curr].bbox.max_z = std::max(bvh_nodes[left].bbox.max_z,
                                                  bvh_nodes[right].bbox.max_z);

            // Move up to the next parent
            curr = bvh_nodes[curr].parent;
        }
    }
}

#ifdef USE_GPU
Workspace::~Workspace() {
    if (current_padded_capacity > 0) {
        free_buf(d_padded_morton);
        free_buf(d_padded_indices);
        current_padded_capacity = 0;
    }
    if (current_flags_capacity > 0) {
        free_buf(d_atomic_flags);
        current_flags_capacity = 0;
    }
}

void compute_morton_and_sort_indices(Workspace& ws, size_t num_particles,
                                     const Vec3& domain_size,
                                     const double* pos_x, const double* pos_y,
                                     const double* pos_z,
                                     uint64_t* morton_codes,
                                     int* sorted_indices) {
    if (num_particles == 0) return;

    double inv_domain_x = 1.0 / domain_size.x;
    double inv_domain_y = 1.0 / domain_size.y;
    double inv_domain_z = 1.0 / domain_size.z;
    double bound = 2097152.0;
    constexpr uint32_t ubound = 2097151u;

    // Generate Morton codes and initialize indices on the GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        pos_x, pos_y, pos_z, morton_codes, sorted_indices)
    for (size_t i = 0; i < num_particles; ++i) {
        uint32_t x = static_cast<uint32_t>(
            fmod(pos_x[i] * inv_domain_x + 1.0, 1.0) * bound);
        if (x > ubound) x = ubound;
        uint32_t y = static_cast<uint32_t>(
            fmod(pos_y[i] * inv_domain_y + 1.0, 1.0) * bound);
        if (y > ubound) y = ubound;
        uint32_t z = static_cast<uint32_t>(
            fmod(pos_z[i] * inv_domain_z + 1.0, 1.0) * bound);
        if (z > ubound) z = ubound;
        morton_codes[i] = morton3D(x, y, z);
        sorted_indices[i] = static_cast<int>(i);
    }

    // Pad to the next power of 2 (Required for Bitonic Sort networks)
    size_t padded_n = 1;
    while (padded_n < num_particles) padded_n <<= 1;

    // Persistent GPU allocation for the padded buffers
    if (padded_n > ws.current_padded_capacity) {
        if (ws.current_padded_capacity > 0) {
            free_buf(ws.d_padded_morton);
            free_buf(ws.d_padded_indices);
        }
        ws.d_padded_morton = alloc_buf<uint64_t>(padded_n);
        ws.d_padded_indices = alloc_buf<int>(padded_n);
        ws.current_padded_capacity = padded_n;
    }

    uint64_t* d_padded_morton = ws.d_padded_morton;
    int* d_padded_indices = ws.d_padded_indices;

    // Initialize the virtual out-of-bounds space on the GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        d_padded_morton, d_padded_indices)
    for (size_t i = 0; i < padded_n; ++i) {
        d_padded_morton[i] = UINT64_MAX;
        d_padded_indices[i] = INT32_MAX;
    }

    // Copy actual particles into the padded buffers
#pragma omp target teams distribute parallel for is_device_ptr( \
        morton_codes, sorted_indices, d_padded_morton, d_padded_indices)
    for (size_t i = 0; i < num_particles; ++i) {
        d_padded_morton[i] = morton_codes[i];
        d_padded_indices[i] = sorted_indices[i];
    }

    // Parallel Bitonic Sort
    for (size_t k = 2; k <= padded_n; k <<= 1) {
        for (size_t j = k >> 1; j > 0; j >>= 1) {
#pragma omp target teams distribute parallel for is_device_ptr( \
        d_padded_morton, d_padded_indices)
            for (size_t i = 0; i < padded_n; ++i) {
                size_t ixj = i ^ j;
                if (ixj > i) {
                    bool ascending = ((i & k) == 0);
                    uint64_t val_i = d_padded_morton[i];
                    uint64_t val_ixj = d_padded_morton[ixj];
                    int idx_i = d_padded_indices[i];
                    int idx_ixj = d_padded_indices[ixj];

                    if (((val_i > val_ixj) ||
                         (val_i == val_ixj && idx_i > idx_ixj)) == ascending) {
                        d_padded_morton[i] = val_ixj;
                        d_padded_morton[ixj] = val_i;
                        int temp_idx = d_padded_indices[i];
                        d_padded_indices[i] = d_padded_indices[ixj];
                        d_padded_indices[ixj] = temp_idx;
                    }
                }
            }
        }
    }

    // Retrieve the valid sorted section back
#pragma omp target teams distribute parallel for is_device_ptr( \
        morton_codes, sorted_indices, d_padded_morton, d_padded_indices)
    for (size_t i = 0; i < num_particles; ++i) {
        morton_codes[i] = d_padded_morton[i];
        sorted_indices[i] = d_padded_indices[i];
    }
}

void build_topology_and_aggregate(
    Workspace& ws, size_t num_particles, const double* sorted_pos_x,
    const double* sorted_pos_y, const double* sorted_pos_z,
    const double* sorted_mass, const double* sorted_eps,
    const uint64_t* morton_codes, BVHNode* bvh_nodes) {
    if (num_particles == 0) return;
    const int n = static_cast<int>(num_particles);
    const int num_nodes = 2 * n - 1;
    const bool has_eps = (sorted_eps != nullptr);

    if (n == 1) {
#pragma omp target is_device_ptr(sorted_pos_x, sorted_pos_y, sorted_pos_z, \
                                     sorted_mass, sorted_eps, bvh_nodes)
        {
            const double px = sorted_pos_x[0];
            const double py = sorted_pos_y[0];
            const double pz = sorted_pos_z[0];
            bvh_nodes[0].parent = -1;
            bvh_nodes[0].left_child = -1;
            bvh_nodes[0].right_child = -1;
            bvh_nodes[0].particle_idx = 0;
            bvh_nodes[0].bbox = {px, py, pz, px, py, pz};
            bvh_nodes[0].mass = sorted_mass[0];
            bvh_nodes[0].com_x = px;
            bvh_nodes[0].com_y = py;
            bvh_nodes[0].com_z = pz;
            bvh_nodes[0].max_eps = has_eps ? sorted_eps[0] : 0.0;
        }
        return;
    }

    // Initialize Leaf Nodes
#pragma omp target teams distribute parallel for is_device_ptr(bvh_nodes)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        bvh_nodes[leaf_idx].particle_idx = i;
        bvh_nodes[leaf_idx].left_child = -1;
        bvh_nodes[leaf_idx].right_child = -1;
    }

    // Construct Internal Nodes (Karras 2012)
#pragma omp target teams distribute parallel for is_device_ptr(morton_codes, \
                                                                   bvh_nodes)
    for (int i = 0; i < n - 1; ++i) {
        // Device-compatible delta function
        auto delta = [=](int idx_a, int idx_b) -> int {
            if (idx_b < 0 || idx_b >= n) return -1;
            uint64_t code_a = morton_codes[idx_a];
            uint64_t code_b = morton_codes[idx_b];
            if (code_a == code_b) {
                return 64 + __builtin_clzll(
                                static_cast<unsigned long long>(idx_a ^ idx_b));
            }
            return __builtin_clzll(code_a ^ code_b);
        };

        int d = (delta(i, i + 1) - delta(i, i - 1)) > 0 ? 1 : -1;
        int delta_min = delta(i, i - d);
        int l_max = 2;
        while (delta(i, i + l_max * d) > delta_min) l_max *= 2;

        int l = 0;
        for (int t = l_max / 2; t >= 1; t /= 2) {
            if (delta(i, i + (l + t) * d) > delta_min) l += t;
        }
        int j = i + l * d;
        int delta_node = delta(i, j);
        int s = 0;
        int t = l;
        do {
            t = (t + 1) >> 1;
            if (s + t < l && delta(i, i + (s + t) * d) > delta_node) s += t;
        } while (t > 1);

        int split = i + s * d + std::min(d, 0);
        int min_idx = std::min(i, j);
        int max_idx = std::max(i, j);

        int left_child = (min_idx == split) ? (n - 1 + split) : split;
        int right_child =
            (max_idx == split + 1) ? (n - 1 + split + 1) : (split + 1);

        bvh_nodes[i].left_child = left_child;
        bvh_nodes[i].right_child = right_child;
        bvh_nodes[i].particle_idx = -1;
        bvh_nodes[left_child].parent = i;
        bvh_nodes[right_child].parent = i;
    }

#pragma omp target is_device_ptr(bvh_nodes)
    {
        bvh_nodes[0].parent = -1;
    }

    // BOTTOM-UP AGGREGATION (OpenMP 4.5, level-synchronous)
    size_t flags_size = static_cast<size_t>(num_nodes);

    if (flags_size > ws.current_flags_capacity) {
        if (ws.current_flags_capacity > 0) {
            free_buf(ws.d_atomic_flags);
        }
        ws.d_atomic_flags = alloc_buf<int>(flags_size);
        ws.current_flags_capacity = flags_size;
    }

    int* d_ready = ws.d_atomic_flags;

    // Mark internal nodes as not ready (0)
#pragma omp target teams distribute parallel for is_device_ptr(d_ready)
    for (int i = 0; i < n - 1; ++i) {
        d_ready[i] = 0;
    }

    // Initialize leaves and mark them ready at level 1
#pragma omp target teams distribute parallel for is_device_ptr(            \
        sorted_pos_x, sorted_pos_y, sorted_pos_z, sorted_mass, sorted_eps, \
            bvh_nodes, d_ready)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        double px = sorted_pos_x[i], py = sorted_pos_y[i], pz = sorted_pos_z[i];

        bvh_nodes[leaf_idx].bbox.min_x = px;
        bvh_nodes[leaf_idx].bbox.max_x = px;
        bvh_nodes[leaf_idx].bbox.min_y = py;
        bvh_nodes[leaf_idx].bbox.max_y = py;
        bvh_nodes[leaf_idx].bbox.min_z = pz;
        bvh_nodes[leaf_idx].bbox.max_z = pz;

        bvh_nodes[leaf_idx].mass = sorted_mass[i];
        bvh_nodes[leaf_idx].com_x = px * sorted_mass[i];
        bvh_nodes[leaf_idx].com_y = py * sorted_mass[i];
        bvh_nodes[leaf_idx].com_z = pz * sorted_mass[i];
        bvh_nodes[leaf_idx].max_eps = has_eps ? sorted_eps[i] : 0.0;

        d_ready[leaf_idx] = 1;
    }

    // Propagate bottom-up one level per kernel launch
    int level = 1;
    int unfinished = 1;
    while (unfinished > 0) {
        unfinished = 0;

#pragma omp target teams distribute parallel for is_device_ptr( \
        bvh_nodes, d_ready) reduction(+ : unfinished)
        for (int i = 0; i < n - 1; ++i) {
            if (d_ready[i] == 0) {
                int left = bvh_nodes[i].left_child;
                int right = bvh_nodes[i].right_child;

                int r_left, r_right;
#pragma omp atomic read
                r_left = d_ready[left];
#pragma omp atomic read
                r_right = d_ready[right];

                // Only consume children finalized in a PREVIOUS kernel launch
                if (r_left > 0 && r_left <= level && r_right > 0 &&
                    r_right <= level) {
                    bvh_nodes[i].bbox.min_x = (bvh_nodes[left].bbox.min_x <
                                               bvh_nodes[right].bbox.min_x)
                                                  ? bvh_nodes[left].bbox.min_x
                                                  : bvh_nodes[right].bbox.min_x;
                    bvh_nodes[i].bbox.max_x = (bvh_nodes[left].bbox.max_x >
                                               bvh_nodes[right].bbox.max_x)
                                                  ? bvh_nodes[left].bbox.max_x
                                                  : bvh_nodes[right].bbox.max_x;
                    bvh_nodes[i].bbox.min_y = (bvh_nodes[left].bbox.min_y <
                                               bvh_nodes[right].bbox.min_y)
                                                  ? bvh_nodes[left].bbox.min_y
                                                  : bvh_nodes[right].bbox.min_y;
                    bvh_nodes[i].bbox.max_y = (bvh_nodes[left].bbox.max_y >
                                               bvh_nodes[right].bbox.max_y)
                                                  ? bvh_nodes[left].bbox.max_y
                                                  : bvh_nodes[right].bbox.max_y;
                    bvh_nodes[i].bbox.min_z = (bvh_nodes[left].bbox.min_z <
                                               bvh_nodes[right].bbox.min_z)
                                                  ? bvh_nodes[left].bbox.min_z
                                                  : bvh_nodes[right].bbox.min_z;
                    bvh_nodes[i].bbox.max_z = (bvh_nodes[left].bbox.max_z >
                                               bvh_nodes[right].bbox.max_z)
                                                  ? bvh_nodes[left].bbox.max_z
                                                  : bvh_nodes[right].bbox.max_z;

                    bvh_nodes[i].mass =
                        bvh_nodes[left].mass + bvh_nodes[right].mass;
                    bvh_nodes[i].com_x =
                        bvh_nodes[left].com_x + bvh_nodes[right].com_x;
                    bvh_nodes[i].com_y =
                        bvh_nodes[left].com_y + bvh_nodes[right].com_y;
                    bvh_nodes[i].com_z =
                        bvh_nodes[left].com_z + bvh_nodes[right].com_z;
                    bvh_nodes[i].max_eps =
                        (bvh_nodes[left].max_eps > bvh_nodes[right].max_eps)
                            ? bvh_nodes[left].max_eps
                            : bvh_nodes[right].max_eps;

#pragma omp atomic write
                    d_ready[i] = level + 1;
                } else {
                    unfinished += 1;
                }
            }
        }
        level++;
    }

// Normalize Center of Mass on GPU
#pragma omp target teams distribute parallel for is_device_ptr(bvh_nodes)
    for (int i = 0; i < num_nodes; ++i) {
        if (bvh_nodes[i].mass > 0.0) {
            bvh_nodes[i].com_x /= bvh_nodes[i].mass;
            bvh_nodes[i].com_y /= bvh_nodes[i].mass;
            bvh_nodes[i].com_z /= bvh_nodes[i].mass;
        }
    }
}

#else

Workspace::~Workspace() = default;

void compute_morton_and_sort_indices(Workspace& /*ws*/, size_t num_particles,
                                     const Vec3& domain_size,
                                     const double* pos_x, const double* pos_y,
                                     const double* pos_z,
                                     uint64_t* morton_codes,
                                     int* sorted_indices) {
    compute_morton_and_sort_indices_cpu(num_particles, domain_size, pos_x,
                                        pos_y, pos_z, morton_codes,
                                        sorted_indices);
}

void build_topology_and_aggregate(
    Workspace& /*ws*/, size_t num_particles, const double* sorted_pos_x,
    const double* sorted_pos_y, const double* sorted_pos_z,
    const double* sorted_mass, const double* sorted_eps,
    const uint64_t* morton_codes, BVHNode* bvh_nodes) {
    build_topology_and_aggregate_cpu(num_particles, sorted_pos_x, sorted_pos_y,
                                     sorted_pos_z, sorted_mass, nullptr,
                                     sorted_eps, morton_codes, bvh_nodes);
}

#endif

}  // namespace LBVH
