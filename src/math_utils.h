#pragma once
#include <cstdint>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Calculates the shortest distance between two points in a periodic domain
#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp declare target
#endif
inline double periodic_displacement(double dx, double domain_size) {
    double half_domain = 0.5 * domain_size;
    dx = (dx > half_domain) ? dx - domain_size : dx;
    dx = (dx < -half_domain) ? dx + domain_size : dx;
    return dx;
}

// Expands a 21-bit integer into 64 bits by inserting 2 zeros after each bit
inline uint64_t splitBy3(uint32_t a) {
    uint64_t x = a & 0x1fffff;  // 21 bits
    x = (x | x << 32) & 0x1f00000000ffff;
    x = (x | x << 16) & 0x1f0000ff0000ff;
    x = (x | x << 8) & 0x100f00f00f00f00f;
    x = (x | x << 4) & 0x10c30c30c30c30c3;
    x = (x | x << 2) & 0x1249249249249249;
    return x;
}

// Combines three 21-bit coordinates into a single 63-bit Morton code
inline uint64_t morton3D(uint32_t x, uint32_t y, uint32_t z) {
    return (splitBy3(x) | (splitBy3(y) << 1) | (splitBy3(z) << 2));
}

inline double min_periodic_dist_sq(double p, double min_b, double max_b,
                                   double domain) {
    // Standard distance to AABB
    double d = 0.0;
    if (p < min_b)
        d = min_b - p;
    else if (p > max_b)
        d = p - max_b;

    // Check wrapped distances
    double d_wrapped_left = 0.0;
    double p_wrapped_left = p + domain;
    if (p_wrapped_left < min_b)
        d_wrapped_left = min_b - p_wrapped_left;
    else if (p_wrapped_left > max_b)
        d_wrapped_left = p_wrapped_left - max_b;

    double d_wrapped_right = 0.0;
    double p_wrapped_right = p - domain;
    if (p_wrapped_right < min_b)
        d_wrapped_right = min_b - p_wrapped_right;
    else if (p_wrapped_right > max_b)
        d_wrapped_right = p_wrapped_right - max_b;

    double min_d =
        (d_wrapped_left < d_wrapped_right) ? d_wrapped_left : d_wrapped_right;
    if (d < min_d) min_d = d;
    return min_d * min_d;
}
#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp end declare target
#endif

namespace RandomUtils {

enum Stream : uint64_t {
    StarFormationDraw = 0x53465F4452415730ULL,  // "SF_DRAW0"
    SupernovaHeatDraw = 0x534E5F4845415431ULL   // "SN_HEAT1"
};

// Sebastiano Vigna's Bijective SplitMix64 finalizer
inline uint64_t mix64(uint64_t x) noexcept {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// Collision-free 4-key hash: (seed, stream, key_a, key_b)
inline uint64_t hash_4x64(uint64_t seed, uint64_t stream, uint64_t key_a,
                          uint64_t key_b) noexcept {
    uint64_t h = mix64(seed ^ (stream * 0xD6E8FEB86659FD93ULL));
    h = mix64(h ^ key_a);
    h = mix64(h ^ key_b);
    return h;
}

// Uniform double in [0, 1) with full 53-bit mantissa precision
inline double uniform01_from_hash(uint64_t seed, uint64_t stream,
                                  uint64_t key_a, uint64_t key_b) noexcept {
    const uint64_t bits = hash_4x64(seed, stream, key_a, key_b);
    return static_cast<double>(bits >> 11) * (1.0 / 9007199254740992.0);
}

}  // namespace RandomUtils
