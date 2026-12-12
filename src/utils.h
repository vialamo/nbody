#pragma once
#include <omp.h>

#include <string>

struct Config;

inline bool is_gpu_offload_active() {
#ifdef USE_GPU
    static const bool active = []() {
        bool on_host = true;
#pragma omp target map(from : on_host)
        {
            on_host = omp_is_initial_device();
        }
        return !on_host;
    }();
    return active;
#else
    return false;
#endif
}

template <typename T>
T* alloc_buf(size_t n) {
    if (is_gpu_offload_active()) {
        return static_cast<T*>(
            omp_target_alloc(n * sizeof(T), omp_get_default_device()));
    }
    return new T[n];
}

template <typename T>
void free_buf(T*& ptr) {
    if (!ptr) return;
    if (is_gpu_offload_active()) {
        omp_target_free(ptr, omp_get_default_device());
    } else {
        delete[] ptr;
    }
    ptr = nullptr;
}

namespace Utils {
std::string get_timestamp();
std::string generate_directory_name(const Config& config,
                                    const std::string& timestamp);
}  // namespace Utils
