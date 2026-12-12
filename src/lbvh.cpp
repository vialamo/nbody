#define ENABLE_GPU_TARGET

#include "lbvh.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <vector>

#include "math_utils.h"
#include "types.h"
#include "utils.h"

namespace LBVH {

namespace {

// Bridges std::vector host calls (e.g. gas.build_lbvh, sort_spatially) into the
// unified Workspace& functions. Zero-copy on CPU; stages via omp_target_memcpy
// when GPU offload is active so is_device_ptr always receives device pointers.
struct HostVectorBridge {
    Workspace ws;
    std::vector<int> host_bbox_flags;

#ifdef USE_GPU
    size_t capacity = 0;
    size_t bvh_capacity = 0;
    double *d_px = nullptr, *d_py = nullptr, *d_pz = nullptr;
    double *d_mass = nullptr, *d_h = nullptr;
    uint64_t* d_morton = nullptr;
    int* d_indices = nullptr;
    BVHNode* d_bvh = nullptr;

    void ensure_device_staging(size_t n, bool need_bvh) {
        if (n > capacity) {
            free_buf(d_px);
            free_buf(d_py);
            free_buf(d_pz);
            free_buf(d_mass);
            free_buf(d_h);
            free_buf(d_morton);
            free_buf(d_indices);
            d_px = alloc_buf<double>(n);
            d_py = alloc_buf<double>(n);
            d_pz = alloc_buf<double>(n);
            d_mass = alloc_buf<double>(n);
            d_h = alloc_buf<double>(n);
            d_morton = alloc_buf<uint64_t>(n);
            d_indices = alloc_buf<int>(n);
            capacity = n;
        }
        if (need_bvh) {
            const size_t nodes = 2 * n - 1;
            if (nodes > bvh_capacity) {
                free_buf(d_bvh);
                d_bvh = alloc_buf<BVHNode>(nodes);
                bvh_capacity = nodes;
            }
        }
    }

    ~HostVectorBridge() {
        free_buf(d_px);
        free_buf(d_py);
        free_buf(d_pz);
        free_buf(d_mass);
        free_buf(d_h);
        free_buf(d_morton);
        free_buf(d_indices);
        free_buf(d_bvh);
    }
#endif
};

HostVectorBridge& shared_bridge() {
    static HostVectorBridge bridge;
    return bridge;
}

std::mutex& shared_bridge_mutex() {
    static std::mutex m;
    return m;
}

}  // namespace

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

    const double inv_domain_x = 1.0 / domain_size.x;
    const double inv_domain_y = 1.0 / domain_size.y;
    const double inv_domain_z = 1.0 / domain_size.z;
    constexpr double bound = 2097152.0;
    constexpr uint32_t ubound = 2097151u;

    // Pad to the next power of 2 (required for bitonic sorting networks)
    size_t padded_n = 1;
    while (padded_n < num_particles) padded_n <<= 1;
    const bool needs_padding = (padded_n > num_particles);

    uint64_t* work_morton = morton_codes;
    int* work_indices = sorted_indices;

    if (needs_padding) {
        if (padded_n > ws.current_padded_capacity) {
            if (ws.current_padded_capacity > 0) {
                free_buf(ws.d_padded_morton);
                free_buf(ws.d_padded_indices);
            }
            ws.d_padded_morton = alloc_buf<uint64_t>(padded_n);
            ws.d_padded_indices = alloc_buf<int>(padded_n);
            ws.current_padded_capacity = padded_n;
        }
        work_morton = ws.d_padded_morton;
        work_indices = ws.d_padded_indices;
    }

    // Fused Morton quantization + power-of-two sentinel padding
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        pos_x, pos_y, pos_z, work_morton, work_indices)
#else
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < padded_n; ++i) {
        if (i < num_particles) {
            double fx = fmod(pos_x[i] * inv_domain_x, 1.0);
            if (fx < 0.0) fx += 1.0;
            double fy = fmod(pos_y[i] * inv_domain_y, 1.0);
            if (fy < 0.0) fy += 1.0;
            double fz = fmod(pos_z[i] * inv_domain_z, 1.0);
            if (fz < 0.0) fz += 1.0;

            uint32_t x = static_cast<uint32_t>(fx * bound);
            if (x > ubound) x = ubound;
            uint32_t y = static_cast<uint32_t>(fy * bound);
            if (y > ubound) y = ubound;
            uint32_t z = static_cast<uint32_t>(fz * bound);
            if (z > ubound) z = ubound;

            work_morton[i] = morton3D(x, y, z);
            work_indices[i] = static_cast<int>(i);
        } else {
            work_morton[i] = UINT64_MAX;
            work_indices[i] = INT32_MAX;
        }
    }

    // Parallel Bitonic Sort over active butterfly pairs
    if (padded_n > 1) {
        const size_t half_n = padded_n >> 1;

#ifndef USE_GPU
#pragma omp parallel
#endif
        for (size_t k = 2; k <= padded_n; k <<= 1) {
            for (size_t j = k >> 1; j > 0; j >>= 1) {
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        work_morton, work_indices)
#else
#pragma omp for schedule(static)
#endif
                for (size_t t = 0; t < half_n; ++t) {
                    const size_t low_mask = j - 1;
                    const size_t i = ((t & ~low_mask) << 1) | (t & low_mask);
                    const size_t ixj = i | j;

                    const int idx_i = work_indices[i];
                    const int idx_ixj = work_indices[ixj];
                    if (idx_i == idx_ixj) continue;  // Both padding sentinels

                    const uint64_t val_i = work_morton[i];
                    const uint64_t val_ixj = work_morton[ixj];
                    const bool ascending = ((i & k) == 0);

                    if (((val_i > val_ixj) ||
                         (val_i == val_ixj && idx_i > idx_ixj)) == ascending) {
                        work_morton[i] = val_ixj;
                        work_morton[ixj] = val_i;
                        work_indices[i] = idx_ixj;
                        work_indices[ixj] = idx_i;
                    }
                }
            }
        }
    }

    // Copy valid sorted prefix back when padded buffers were used
    if (needs_padding) {
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        morton_codes, sorted_indices, work_morton, work_indices)
#else
#pragma omp parallel for schedule(static)
#endif
        for (size_t i = 0; i < num_particles; ++i) {
            morton_codes[i] = work_morton[i];
            sorted_indices[i] = work_indices[i];
        }
    }
}

void build_topology_and_aggregate(
    Workspace& ws, size_t num_particles, const double* sorted_pos_x,
    const double* sorted_pos_y, const double* sorted_pos_z,
    const double* sorted_mass, const double* sorted_eps,
    const uint64_t* morton_codes, BVHNode* bvh_nodes, const double* sorted_h) {
    if (num_particles == 0) return;
    const int n = static_cast<int>(num_particles);
    const int num_nodes = 2 * n - 1;
    const bool has_eps = (sorted_eps != nullptr);
    const bool has_h = (sorted_h != nullptr);

    if (n == 1) {
#ifdef USE_GPU
#pragma omp target is_device_ptr(sorted_pos_x, sorted_pos_y, sorted_pos_z, \
                                     sorted_mass, sorted_eps, sorted_h,    \
                                     bvh_nodes)
#endif
        {
            const double px = sorted_pos_x[0];
            const double py = sorted_pos_y[0];
            const double pz = sorted_pos_z[0];
            const double radius = has_h ? sorted_h[0] : 0.0;
            bvh_nodes[0].parent = -1;
            bvh_nodes[0].left_child = -1;
            bvh_nodes[0].right_child = -1;
            bvh_nodes[0].particle_idx = 0;
            bvh_nodes[0].bbox = {px - radius, py - radius, pz - radius,
                                 px + radius, py + radius, pz + radius};
            bvh_nodes[0].mass = sorted_mass[0];
            bvh_nodes[0].com_x = px;
            bvh_nodes[0].com_y = py;
            bvh_nodes[0].com_z = pz;
            bvh_nodes[0].max_eps = has_eps ? sorted_eps[0] : 0.0;
        }
        return;
    }

    // Initialize Leaf Nodes
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(bvh_nodes)
#else
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        bvh_nodes[leaf_idx].particle_idx = i;
        bvh_nodes[leaf_idx].left_child = -1;
        bvh_nodes[leaf_idx].right_child = -1;
    }

    // Construct Internal Nodes (Karras 2012)
#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(morton_codes, \
                                                                   bvh_nodes)
#else
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n - 1; ++i) {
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

#ifdef USE_GPU
#pragma omp target is_device_ptr(bvh_nodes)
#endif
    {
        bvh_nodes[0].parent = -1;
    }

    // Bottom-up aggregation (level-synchronous across GPU and CPU)
    const size_t flags_size = static_cast<size_t>(num_nodes);
    if (flags_size > ws.current_flags_capacity) {
        if (ws.current_flags_capacity > 0) {
            free_buf(ws.d_atomic_flags);
        }
        ws.d_atomic_flags = alloc_buf<int>(flags_size);
        ws.current_flags_capacity = flags_size;
    }

    int* d_ready = ws.d_atomic_flags;

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(d_ready)
#else
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n - 1; ++i) {
        d_ready[i] = 0;
    }

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(            \
        sorted_pos_x, sorted_pos_y, sorted_pos_z, sorted_mass, sorted_eps, \
            sorted_h, bvh_nodes, d_ready)
#else
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        double px = sorted_pos_x[i], py = sorted_pos_y[i], pz = sorted_pos_z[i];
        double radius = has_h ? sorted_h[i] : 0.0;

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
        bvh_nodes[leaf_idx].max_eps = has_eps ? sorted_eps[i] : 0.0;

        d_ready[leaf_idx] = 1;
    }

    int level = 1;
    int unfinished = 1;
    while (unfinished > 0) {
        unfinished = 0;

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr( \
        bvh_nodes, d_ready) reduction(+ : unfinished)
#else
#pragma omp parallel for schedule(static) reduction(+ : unfinished)
#endif
        for (int i = 0; i < n - 1; ++i) {
            if (d_ready[i] == 0) {
                int left = bvh_nodes[i].left_child;
                int right = bvh_nodes[i].right_child;

                int r_left, r_right;
#pragma omp atomic read
                r_left = d_ready[left];
#pragma omp atomic read
                r_right = d_ready[right];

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

#ifdef USE_GPU
#pragma omp target teams distribute parallel for is_device_ptr(bvh_nodes)
#else
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < num_nodes; ++i) {
        if (bvh_nodes[i].mass > 0.0) {
            bvh_nodes[i].com_x /= bvh_nodes[i].mass;
            bvh_nodes[i].com_y /= bvh_nodes[i].mass;
            bvh_nodes[i].com_z /= bvh_nodes[i].mass;
        }
    }
}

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

    std::lock_guard<std::mutex> lock(shared_bridge_mutex());
    auto& bridge = shared_bridge();

#ifdef USE_GPU
    if (is_gpu_offload_active()) {
        const int host_dev = omp_get_initial_device();
        const int gpu_dev = omp_get_default_device();
        bridge.ensure_device_staging(num_particles, /*need_bvh=*/false);

        omp_target_memcpy(bridge.d_px, pos_x.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_py, pos_y.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_pz, pos_z.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);

        compute_morton_and_sort_indices(bridge.ws, num_particles, domain_size,
                                        bridge.d_px, bridge.d_py, bridge.d_pz,
                                        bridge.d_morton, bridge.d_indices);

        omp_target_memcpy(morton_codes.data(), bridge.d_morton,
                          num_particles * sizeof(uint64_t), 0, 0, host_dev,
                          gpu_dev);
        omp_target_memcpy(sorted_indices.data(), bridge.d_indices,
                          num_particles * sizeof(int), 0, 0, host_dev, gpu_dev);
        return;
    }
#endif

    compute_morton_and_sort_indices(bridge.ws, num_particles, domain_size,
                                    pos_x.data(), pos_y.data(), pos_z.data(),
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
    const size_t num_nodes = 2 * num_particles - 1;
    bvh_nodes.resize(num_nodes);

    std::lock_guard<std::mutex> lock(shared_bridge_mutex());
    auto& bridge = shared_bridge();

#ifdef USE_GPU
    if (is_gpu_offload_active()) {
        const int host_dev = omp_get_initial_device();
        const int gpu_dev = omp_get_default_device();
        bridge.ensure_device_staging(num_particles, /*need_bvh=*/true);

        omp_target_memcpy(bridge.d_px, sorted_pos_x.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_py, sorted_pos_y.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_pz, sorted_pos_z.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_mass, sorted_mass.data(),
                          num_particles * sizeof(double), 0, 0, gpu_dev,
                          host_dev);
        omp_target_memcpy(bridge.d_morton, morton_codes.data(),
                          num_particles * sizeof(uint64_t), 0, 0, gpu_dev,
                          host_dev);

        const double* d_h_ptr = nullptr;
        if (sorted_h != nullptr) {
            omp_target_memcpy(bridge.d_h, sorted_h->data(),
                              num_particles * sizeof(double), 0, 0, gpu_dev,
                              host_dev);
            d_h_ptr = bridge.d_h;
        }

        build_topology_and_aggregate(
            bridge.ws, num_particles, bridge.d_px, bridge.d_py, bridge.d_pz,
            bridge.d_mass, nullptr, bridge.d_morton, bridge.d_bvh, d_h_ptr);

        omp_target_memcpy(bvh_nodes.data(), bridge.d_bvh,
                          num_nodes * sizeof(BVHNode), 0, 0, host_dev, gpu_dev);
        return;
    }
#endif

    build_topology_and_aggregate(
        bridge.ws, num_particles, sorted_pos_x.data(), sorted_pos_y.data(),
        sorted_pos_z.data(), sorted_mass.data(), nullptr, morton_codes.data(),
        bvh_nodes.data(), sorted_h ? sorted_h->data() : nullptr);
}

void update_h_and_bboxes(size_t num_particles, const std::vector<double>& pos_x,
                         const std::vector<double>& pos_y,
                         const std::vector<double>& pos_z,
                         const std::vector<double>& h,
                         std::vector<BVHNode>& bvh_nodes) {
    if (num_particles == 0) return;
    const int n = static_cast<int>(num_particles);

    std::lock_guard<std::mutex> lock(shared_bridge_mutex());
    auto& flags_vec = shared_bridge().host_bbox_flags;
    int* atomic_flags = nullptr;
    if (n > 1) {
        const size_t needed = static_cast<size_t>(n - 1);
        if (flags_vec.size() < needed) {
            flags_vec.resize(needed);
        }
        atomic_flags = flags_vec.data();
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n - 1; ++i) {
            atomic_flags[i] = 0;
        }
    }

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        int leaf_idx = n - 1 + i;
        double px = pos_x[i], py = pos_y[i], pz = pos_z[i];
        double radius = h[i];

        bvh_nodes[leaf_idx].bbox.min_x = px - radius;
        bvh_nodes[leaf_idx].bbox.max_x = px + radius;
        bvh_nodes[leaf_idx].bbox.min_y = py - radius;
        bvh_nodes[leaf_idx].bbox.max_y = py + radius;
        bvh_nodes[leaf_idx].bbox.min_z = pz - radius;
        bvh_nodes[leaf_idx].bbox.max_z = pz + radius;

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

            curr = bvh_nodes[curr].parent;
        }
    }
}

}  // namespace LBVH
