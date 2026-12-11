#pragma once
#include <atomic>
#include <cstddef>
#include <random>

struct Config;
class GasParticleSystem;
class StarParticleSystem;

// Continuous SSP Mass Return (Leitner & Kravtsov 2011) &
// Stochastic Thermal SNII Feedback (Dalla Vecchia & Schaye 2012)
// MNRAS 426, 140 (arXiv:1203.5667)
class StellarFeedback {
   public:
    explicit StellarFeedback(const Config& config);

    // Evaluates continuous stellar mass/metal return and prompt SNII thermal
    // feedback in a single shared LBVH neighbor pass.
    // Returns the number of gas particles thermally heated by SNII in this step
    size_t apply_feedback(StarParticleSystem& stars, GasParticleSystem& gas,
                          const Config& config, double t, double a);

   private:
    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniform_dist{0.0, 1.0};

    struct ActiveStar {
        size_t idx;
        double dm_eject;
        uint8_t do_mass_return;
        uint8_t do_sn_burst;
        uint8_t was_exploded;
    };

    // Move-friendly wrapper so std::vector<AtomicFlag> can resize cleanly
    struct AtomicFlag {
        std::atomic<uint8_t> v{0};

        AtomicFlag() noexcept = default;
        AtomicFlag(const AtomicFlag& other) noexcept
            : v(other.v.load(std::memory_order_relaxed)) {}
        AtomicFlag& operator=(const AtomicFlag& other) noexcept {
            v.store(other.v.load(std::memory_order_relaxed),
                    std::memory_order_relaxed);
            return *this;
        }
    };

    // 64-byte aligned (one cache line per particle) to avoid false sharing
    // across threads updating adjacent particle indices during Pass 1
    struct alignas(64) GasDelta {
        double dm = 0.0;    // Added ejecta mass
        double dp_x = 0.0;  // Relative momentum sum: sum_s dm_s * (v_sx - v_0x)
        double dp_y = 0.0;  // Relative momentum sum: sum_s dm_s * (v_sy - v_0y)
        double dp_z = 0.0;  // Relative momentum sum: sum_s dm_s * (v_sz - v_0z)
        double dk_rel =
            0.0;            // Relative KE sum: sum_s 0.5 * dm_s * |v_s - v_0|^2
        double dm_z = 0.0;  // Added metal mass
        double dE_sn = 0.0;  // Added conserved SNII thermal energy
        double pad = 0.0;
    };

    // Persistent workspace avoids per-step heap allocations and full-array
    // memsets
    struct FeedbackWorkspace {
        std::vector<ActiveStar> active_stars;
        std::vector<GasDelta> deltas;
        std::vector<AtomicFlag> touched;
        std::vector<int> touched_indices;

        void prepare(size_t n_gas, size_t max_expected_touched) {
            if (deltas.size() < n_gas) {
                deltas.resize(n_gas);
            }
            if (touched.size() < n_gas) {
                touched.resize(n_gas);
            }
            touched_indices.clear();
            const size_t reserve_count = std::min(n_gas, max_expected_touched);
            if (touched_indices.capacity() < reserve_count) {
                touched_indices.reserve(reserve_count);
            }
        }
    };

    FeedbackWorkspace ws;
};
