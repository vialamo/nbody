#include "logger.h"

#include <omp.h>
#include <sys/resource.h>
#include <unistd.h>  // For sysconf and _SC_PAGESIZE

#include <iomanip>
#include <iostream>
#include <sstream>

#include "config.h"
#include "diagnostics.h"

namespace {
// Returns the Peak Resident Set Size (RSS) in Megabytes
double get_peak_memory_usage_MB() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);

    // On Linux, ru_maxrss is returned in Kilobytes.
    // Divide by 1024 to get Megabytes
    return static_cast<double>(usage.ru_maxrss) / 1024.0;
}

// Returns the Current Resident Set Size (RSS) in Megabytes
double get_current_memory_usage_MB() {
    // /proc/self/statm contains memory stats for the current process
    std::ifstream statm("/proc/self/statm");
    if (!statm.is_open()) {
        return 0.0;  // Fallback in case of an error
    }

    long virtual_size, rss_pages;
    // The first value is total virtual memory,
    // the second is current RSS in pages
    statm >> virtual_size >> rss_pages;
    statm.close();

    // Linux allocates memory in "pages" (usually 4096 bytes).
    // Multiply the page count by the page size to get total bytes
    long page_size_bytes = sysconf(_SC_PAGESIZE);

    // Convert bytes to Megabytes
    return static_cast<double>(rss_pages * page_size_bytes) / (1024.0 * 1024.0);
}
}  // namespace

std::string Logger::format_double(double val, int precision, bool scientific) {
    std::stringstream ss;
    if (scientific) {
        ss << std::scientific;
    } else {
        ss << std::fixed;
    }
    ss << std::setprecision(precision) << val;
    return ss.str();
}

Logger::Logger(const std::string& run_dir)
    : start_time(std::chrono::high_resolution_clock::now()) {
    std::string log_filename = run_dir + "/diagnostics.csv";
    log_file.open(log_filename);
    if (!log_file.is_open()) {
        std::cerr << "Warning: Could not open log file: " << log_filename
                  << "\n";
    }
}

Logger::~Logger() {
    if (log_file.is_open()) {
        log_file.close();
    }
}

void Logger::write_header() {
    if (!log_file.is_open() || header_written) return;

    log_file
        << "cycle,i_sim_time,sim_time,scale_factor,"
        << "total_mass_gas,total_mass_dm,total_momentum_gas_x,total_"
           "momentum_gas_y,total_momentum_gas_z,total_momentum_dm_x,total_"
           "momentum_dm_y,total_momentum_dm_z,"
        << "ke_gas,ke_dm,ie_gas,radiated_energy,heated_energy,"
        << "dt_cfl,dt_gravity,dt_cool,dt_final,"
        << "max_gas_density,max_gas_pressure,max_gas_velocity,"
        << "wall_time_total,wall_time_pm,wall_time_pp,wall_time_hydro,"
           "wall_time_cooling,wall_time_tree,wall_time_density,wall_time_io,"
           "cumulative_wall_time,wall_time_GPU_transf,wall_time_GPU_back,"
           "wall_time_GPU_compute,memory_peak,memory_current\n";
    header_written = true;
}

void Logger::log(const Diagnostics& diag, const Config& conf) {
    if (!header_written) {
        write_header();
    }

    auto now = std::chrono::high_resolution_clock::now();
    double wall_time_s =
        std::chrono::duration_cast<std::chrono::duration<double> >(now -
                                                                   start_time)
            .count();

    int peak_mem = get_peak_memory_usage_MB();
    int curr_mem = get_current_memory_usage_MB();

    double PP_time = std::max(diag.get_average(TimerRegion::PP),
                              diag.get_average(TimerRegion::PP_GPU));

    double physical_softening =
        diag.softening_length * diag.scale_factor * conf.unit_length_mpc;

    // Write to CSV file
    if (log_file.is_open()) {
        log_file << diag.cycle << "," << diag.ti_total_time << ","
                 << diag.sim_time << "," << diag.scale_factor << ","
                 << diag.total_mass_gas << "," << diag.dm_metrics.total_mass
                 << "," << diag.total_momentum_gas.x() << ","
                 << diag.total_momentum_gas.y() << ","
                 << diag.total_momentum_gas.z() << ","
                 << diag.dm_metrics.total_momentum.x << ","
                 << diag.dm_metrics.total_momentum.y << ","
                 << diag.dm_metrics.total_momentum.z << "," << diag.ke_gas
                 << "," << diag.dm_metrics.ke << "," << diag.ie_gas << ","
                 << diag.total_radiated_energy << ","
                 << diag.total_heated_energy << "," << diag.dt_cfl << ","
                 << diag.dt_gravity << "," << diag.dt_cool << ","
                 << diag.dt_final << "," << diag.max_gas_density << ","
                 << diag.max_gas_pressure << "," << diag.max_gas_velocity << ","
                 << diag.get_average(TimerRegion::Step) << ","
                 << diag.get_average(TimerRegion::PM) << ","
                 << diag.get_average(TimerRegion::PP) << ","
                 << diag.get_average(TimerRegion::Hydro) << ","
                 << diag.get_average(TimerRegion::Cool) << ","
                 << diag.get_average(TimerRegion::Tree) << ","
                 << diag.get_average(TimerRegion::Density) << ","
                 << diag.get_io_time() << "," << wall_time_s << ","
                 << diag.get_prof_average(GPUProfRegion::Transf) / 1000.0 << ","
                 << diag.get_prof_average(GPUProfRegion::Ret) / 1000.0 << ","
                 << diag.get_prof_average(GPUProfRegion::Compute) / 1000.0
                 << "," << peak_mem << "," << curr_mem << "\n"
                 << std::flush;
    }

    // Write to stdout
    std::cout << "[Cycle " << diag.cycle << "] "
              << "Mem (peak/curr MB): " << peak_mem << ", " << curr_mem << " | "
              << "Wall: " << format_double(wall_time_s, 1) << "s | "
              << "SimTime: " << format_double(diag.sim_time, 3) << " | "
              << "a: " << format_double(diag.scale_factor, 3) << "\n";

    std::cout << "  [Physics]" << "\n";
    std::cout << "    - Mass Err: " << format_double(diag.mass_err, 1, true)
              << " | Momentum: " << format_double(diag.total_momentum, 1, true)
              << " | DM Err: "
              << format_double(diag.dm_metrics.energy_err, 1, true)
              << " | Gas Err: " << format_double(diag.gas_energy_err, 1, true)
              << "\n";

    std::cout << "    - Vol Err: " << format_double(diag.volume_error, 1, true)
              << " | Ill: " << format_double(diag.ill_cond_percent, 1, true)
              << "% | Clamp: " << format_double(diag.h_clamp_percent, 1, true)
              << "%\n";

    std::cout << "    - Softening: "
              << format_double(diag.softening_length, 2, true)
              << " | Physical softening (mpc): "
              << format_double(physical_softening, 2, true) << "\n";

    std::cout << "  [Stability]\n";
    std::cout << "    - Timestep (Macro): "
              << format_double(diag.dt_final, 1, true);
    if (conf.individual_particle_timesteps) {
        std::cout << "(" << diag.ti_dt_level << ") | Particles/step: "
                  << format_double(diag.percent_particles_updated, 1)
                  << "% | Wake: "
                  << format_double(diag.forced_wakeup_percent, 1, false)
                  << "%\n";
    } else {
        std::cout << " | Grav: " << format_double(diag.dt_gravity, 1, true)
                  << " | CFL: " << format_double(diag.dt_cfl, 1, true) << "\n";
    }

    std::cout << "  [Performance (ms / cycle)]" << "\n";
    std::cout << "    - Step: "
              << format_double(diag.get_average(TimerRegion::Step) * 1000.0, 0)
              << " | Overhead: "
              << format_double(diag.get_average_overhead() * 1000.0, 0)
              << " | PM: "
              << format_double(diag.get_average(TimerRegion::PM) * 1000.0, 0)
              << " | PP: " << format_double(PP_time * 1000.0, 0) << " | Hydro: "
              << format_double(diag.get_average(TimerRegion::Hydro) * 1000.0, 0)
              << " | Cool: "
              << format_double(diag.get_average(TimerRegion::Cool) * 1000.0, 0)
              << " | Stars: "
              << format_double(diag.get_average(TimerRegion::Stars) * 1000.0, 0)
              << "\n          | Timer: "
              << format_double(diag.get_average(TimerRegion::Timer) * 1000.0, 0)
              << " | Sync: "
              << format_double(diag.get_average(TimerRegion::Sync) * 1000.0, 0)
              << " | Tree: "
              << format_double(diag.get_average(TimerRegion::Tree) * 1000.0, 0)
              << " | Dens: "
              << format_double(diag.get_average(TimerRegion::Density) * 1000.0,
                               0)
              << " | KDK: "
              << format_double(diag.get_average(TimerRegion::KDK) * 1000.0, 0)
              << "\n"
              << "    - I/O Spike: "
              << format_double(diag.get_io_time() * 1000.0, 0) << "\n";
    if (diag.get_prof_average(GPUProfRegion::Compute) > 0.0) {
        std::cout << "    - GPU Transfer: "
                  << format_double(
                         diag.get_prof_average(GPUProfRegion::Transf) / 1000.0,
                         1)
                  << " | Return: "
                  << format_double(
                         diag.get_prof_average(GPUProfRegion::Ret) / 1000.0, 1)
                  << " | Compute: "
                  << format_double(
                         diag.get_prof_average(GPUProfRegion::Compute) / 1000.0,
                         1)
                  << " | Tree: "
                  << format_double(
                         diag.get_prof_average(GPUProfRegion::Tree) / 1000.0, 1)
                  << " | Dens: "
                  << format_double(
                         diag.get_prof_average(GPUProfRegion::Dens) / 1000.0, 1)
                  << "\n";
    }
    std::cout << "-------------------------------------------------------------"
                 "---------"
              << "\n";

    if (diag.non_converged_cooling_particles > 0) {
        std::cout << "  [WARNING] Cooling solver failed to converge in "
                  << diag.non_converged_cooling_particles << " particles\n";
    }
    if (diag.h_non_converged_cases > 0) {
        std::cout << "  [WARNING] h non converged cases: "
                  << diag.h_non_converged_cases << "\n";
    }
    if (diag.not_enough_nbg_cases > 0) {
        std::cout << "  [WARNING] Density: not enough neighbor cases: "
                  << diag.not_enough_nbg_cases << "\n";
    }
    if (diag.riemann_failed_cases > 0) {
        std::cout << "  [WARNING] Riemann failed cases: "
                  << diag.riemann_failed_cases << "\n";
    }
    if (diag.particles_at_min_dt > 0) {
        std::cout << "  [WARNING] Particles at min dt cases: "
                  << diag.particles_at_min_dt << "\n";
    }
}

void Logger::print_startup_info(const Config& config) {
    std::cout << "\nInternal Unit System\n";
    std::cout << "1.0 Code Length   = " << config.unit_length_mpc
              << " comoving Mpc\n";
    std::cout << "1.0 Code Time     = " << config.unit_time_gyr << " Gyr\n";
    std::cout << "1.0 Code Velocity = " << config.unit_velocity_kms
              << " km/s\n";
    std::cout << "1.0 Code Mass     = " << config.unit_mass_msun
              << " Solar Masses\n";
    std::cout << "G = " << config.G << "\n" << std::endl;

    std::cout << "Mesh Size = " << config.mesh_size_1d << "\n";
    std::cout << "Initial Setup = "
              << InitialConfig::to_string(config.initial_setup) << "\n";
    if (config.individual_particle_timesteps) {
        std::cout << "Base timestep: " << config.fixed_dt << "\n";
    }

    std::cout << "Threads: " << omp_get_max_threads() << " | ";
    int num_devices = omp_get_num_devices();
    if (num_devices == 0) {
        std::cout << "GPU: not available\n" << std::endl;
    } else {
        if (config.using_GPU) {
            std::cout << "GPU: enabled\n";
            int threads = 0, teams = 0;
#pragma omp target teams distribute parallel for map(tofrom : threads, teams)
            for (int i = 0; i < 16384; i++) {
                if (omp_get_team_num() == 0 && omp_get_thread_num() == 0) {
                    threads = omp_get_num_threads();
                    teams = omp_get_num_teams();
                }
            }
            std::cout << "Device teams: " << teams << "\n";
            std::cout << "Device threads per team: " << threads << "\n"
                      << std::endl;
        } else {
            std::cout << "GPU: disabled\n" << std::endl;
        }
    }
}
