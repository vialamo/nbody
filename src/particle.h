#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

#include "lbvh.h"
#include "types.h"

class ParticleBase {
   public:
    size_t num_particles = 0;

    // Core kinematics
    std::vector<double> pos_x, pos_y,
        pos_z;  // Comoving coordinates [Code Length]
    std::vector<double> vel_x, vel_y,
        vel_z;  // Comoving velocity [Code Velocity]
    std::vector<double> acc_x, acc_y,
        acc_z;  // Comoving gravitational acceleration
                // [Code Vel / Code Time]
    std::vector<double> acc_pm_x, acc_pm_y,
        acc_pm_z;  // Cached long-range PM acceleration [Code Vel / Code Time]
    std::vector<double> mass;  // [Code Mass]

    EnergyBudget budget;

    // Spatial hashing & LBVH
    std::vector<CIC_Data> cic_data;
    std::vector<uint64_t> morton_codes;
    std::vector<int> sorted_indices;
    std::vector<BVHNode> bvh_nodes;

    // Hierarchical block time-stepping
    uint64_t ti_global_time = 0;
    std::vector<uint64_t> ti_step;
    std::vector<uint64_t> ti_current;
    std::vector<uint64_t> ti_end;

    std::vector<uint8_t> is_active;
    std::vector<int> active_indices;

    size_t get_num_active() const { return active_indices.size(); }

    void reset_active_accels() {
        size_t num_active = get_num_active();
        if (num_active == 0) return;
#pragma omp parallel for schedule(static)
        for (size_t k = 0; k < num_active; ++k) {
            const size_t i = active_indices[k];
            acc_x[i] = 0.0;
            acc_y[i] = 0.0;
            acc_z[i] = 0.0;
        }
    }

    void seed_active_accels_from_pm() {
        size_t num_active = get_num_active();
        if (num_active == 0) return;
#pragma omp parallel for schedule(static)
        for (size_t k = 0; k < num_active; ++k) {
            const size_t i = active_indices[k];
            acc_x[i] = acc_pm_x[i];
            acc_y[i] = acc_pm_y[i];
            acc_z[i] = acc_pm_z[i];
        }
    }

    ParticleView view() {
        return {num_particles,  ti_global_time,    pos_x.data(),  pos_y.data(),
                pos_z.data(),   vel_x.data(),      vel_y.data(),  vel_z.data(),
                acc_x.data(),   acc_y.data(),      acc_z.data(),  mass.data(),
                ti_step.data(), ti_current.data(), ti_end.data(), &budget};
    }

    ConstParticleView const_view() const {
        return {num_particles,  ti_global_time,    pos_x.data(),  pos_y.data(),
                pos_z.data(),   vel_x.data(),      vel_y.data(),  vel_z.data(),
                acc_x.data(),   acc_y.data(),      acc_z.data(),  mass.data(),
                ti_step.data(), ti_current.data(), ti_end.data(), &budget};
    }

   protected:
    // Reusable scratch buffers for sort_arrays()
    std::vector<double> scratch_double;
    std::vector<uint8_t> scratch_uint8;
    std::vector<uint64_t> scratch_uint64;
    std::vector<CIC_Data> scratch_cic;

    bool compute_morton_order(const Vec3& domain_size) {
        if (num_particles <= 1) return false;
        LBVH::compute_morton_and_sort_indices(num_particles, domain_size, pos_x,
                                              pos_y, pos_z, morton_codes,
                                              sorted_indices);
        return true;
    }

    void reserve_base(size_t n, bool reserve_bvh = true) {
        if (n == 0) return;

        pos_x.reserve(n);
        pos_y.reserve(n);
        pos_z.reserve(n);

        vel_x.reserve(n);
        vel_y.reserve(n);
        vel_z.reserve(n);

        acc_x.reserve(n);
        acc_y.reserve(n);
        acc_z.reserve(n);

        acc_pm_x.reserve(n);
        acc_pm_y.reserve(n);
        acc_pm_z.reserve(n);

        mass.reserve(n);
        cic_data.reserve(n);

        morton_codes.reserve(n);
        sorted_indices.reserve(n);
        if (reserve_bvh) {
            bvh_nodes.reserve(2 * n - 1);
        }

        ti_step.reserve(n);
        ti_current.reserve(n);
        ti_end.reserve(n);

        is_active.reserve(n);
        active_indices.reserve(n);
    }

    void add_base_particle(double px, double py, double pz, double vx,
                           double vy, double vz, double m, double ax = 0,
                           double ay = 0, double az = 0, double apmx = 0,
                           double apmy = 0, double apmz = 0, uint64_t step = 0,
                           uint64_t current = 0, uint64_t end = 0,
                           uint8_t active = 1) {
        pos_x.push_back(px);
        pos_y.push_back(py);
        pos_z.push_back(pz);
        vel_x.push_back(vx);
        vel_y.push_back(vy);
        vel_z.push_back(vz);
        acc_x.push_back(ax);
        acc_y.push_back(ay);
        acc_z.push_back(az);
        acc_pm_x.push_back(apmx);
        acc_pm_y.push_back(apmy);
        acc_pm_z.push_back(apmz);
        mass.push_back(m);
        ti_step.push_back(step);
        ti_current.push_back(current);
        ti_end.push_back(end);
        is_active.push_back(active);
        cic_data.emplace_back();

        if (active) {
            active_indices.push_back(num_particles);
        }
        num_particles++;
    }

    void sort_base_arrays(const std::vector<int>& order) {
        permute_array(pos_x, scratch_double, order);
        permute_array(pos_y, scratch_double, order);
        permute_array(pos_z, scratch_double, order);
        permute_array(vel_x, scratch_double, order);
        permute_array(vel_y, scratch_double, order);
        permute_array(vel_z, scratch_double, order);
        permute_array(acc_x, scratch_double, order);
        permute_array(acc_y, scratch_double, order);
        permute_array(acc_z, scratch_double, order);
        permute_array(acc_pm_x, scratch_double, order);
        permute_array(acc_pm_y, scratch_double, order);
        permute_array(acc_pm_z, scratch_double, order);
        permute_array(mass, scratch_double, order);
        permute_array(ti_step, scratch_uint64, order);
        permute_array(ti_current, scratch_uint64, order);
        permute_array(ti_end, scratch_uint64, order);
        permute_array(is_active, scratch_uint8, order);
        // permute_array(cic_data, scratch_cic, order);

        active_indices.clear();
        for (size_t i = 0; i < num_particles; ++i) {
            if (is_active[i]) {
                active_indices.push_back(i);
            }
        }
    }

    template <typename T>
    static void permute_array(std::vector<T>& arr, std::vector<T>& scratch,
                              const std::vector<int>& order) {
        const size_t n = arr.size();
        if (n == 0) return;
        if (scratch.size() != n) scratch.resize(n);

#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            scratch[i] = arr[order[i]];
        }
        arr.swap(scratch);
    }

    void remove_base_particle(size_t idx) {
        const size_t n = num_particles;

        // Core kinematics
        swap_and_pop(pos_x, idx, n);
        swap_and_pop(pos_y, idx, n);
        swap_and_pop(pos_z, idx, n);
        swap_and_pop(vel_x, idx, n);
        swap_and_pop(vel_y, idx, n);
        swap_and_pop(vel_z, idx, n);
        swap_and_pop(acc_x, idx, n);
        swap_and_pop(acc_y, idx, n);
        swap_and_pop(acc_z, idx, n);
        swap_and_pop(acc_pm_x, idx, n);
        swap_and_pop(acc_pm_y, idx, n);
        swap_and_pop(acc_pm_z, idx, n);
        swap_and_pop(mass, idx, n);

        // Spatial hashing (bvh_nodes is rebuilt in build_lbvh)
        swap_and_pop(cic_data, idx, n);
        swap_and_pop(morton_codes, idx, n);
        swap_and_pop(sorted_indices, idx, n);

        // Timeline & active state
        swap_and_pop(ti_step, idx, n);
        swap_and_pop(ti_current, idx, n);
        swap_and_pop(ti_end, idx, n);
        swap_and_pop(is_active, idx, n);
    }

    template <typename T>
    static void swap_and_pop(std::vector<T>& arr, size_t idx,
                             size_t expected_size) {
        if (arr.size() != expected_size) return;
        const size_t last = expected_size - 1;
        if (idx != last) arr[idx] = std::move(arr[last]);
        arr.pop_back();
    }
};
