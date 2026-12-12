#include "cosmology.h"

#include <cmath>
#include <limits>

#include "config.h"
#include "state.h"

namespace Cosmology {

double get_scale_factor(double t, const Config& config) {
    if (!config.expanding_universe) {
        return 1.0;
    }

    if (config.omega_lambda == 0.0) {
        // Einstein-de Sitter
        const double t_init = std::pow(config.a_start, 1.5);
        const double current_t = t_init + t;
        return (current_t > 0.0) ? std::pow(current_t, 2.0 / 3.0) : 0.0;
    }

    // Flat Lambda-CDM
    const double Om = config.omega_m;
    const double Ol = config.omega_lambda;
    const double H0 = 2.0 / (3.0 * std::sqrt(Om));
    const double factor = std::sqrt(Ol / Om);

    const double t_init = (2.0 / (3.0 * H0 * std::sqrt(Ol))) *
                          std::asinh(factor * std::pow(config.a_start, 1.5));
    const double current_t = t_init + t;
    if (current_t <= 0.0) {
        return 0.0;
    }

    const double sinh_term = std::sinh(1.5 * H0 * std::sqrt(Ol) * current_t);
    return std::pow(Om / Ol, 1.0 / 3.0) * std::pow(sinh_term, 2.0 / 3.0);
}

void update(SimState& state, const Config& config) {
    if (!config.expanding_universe) {
        state.scale_factor = 1.0;
        state.hubble_param = 0.0;
        return;
    }

    state.scale_factor = Cosmology::get_scale_factor(state.total_time, config);
    const double a3 =
        state.scale_factor * state.scale_factor * state.scale_factor;

    if (config.omega_lambda == 0.0) {
        // Einstein-de Sitter: H(a) = (2/3) * a^(-3/2)
        state.hubble_param = (2.0 / 3.0) / std::sqrt(a3);
    } else {
        // Flat Lambda-CDM: H(a) = H0 * sqrt(Om / a^3 + Ol)
        const double Om = config.omega_m;
        const double Ol = config.omega_lambda;
        const double H0 = 2.0 / (3.0 * std::sqrt(Om));
        state.hubble_param = H0 * std::sqrt(Om / a3 + Ol);
    }
}

double get_time_from_scale_factor(double a, const Config& config) {
    if (!config.expanding_universe) {
        // Without expansion, 'a' doesn't change
        return std::numeric_limits<double>::infinity();
    }

    if (config.omega_lambda == 0.0) {
        // Einstein-de Sitter
        return std::pow(a, 1.5);
    } else {
        // Lambda-CDM
        const double Om = config.omega_m;
        const double Ol = config.omega_lambda;
        const double H0 = 2.0 / (3.0 * std::sqrt(Om));
        double factor = std::sqrt(Ol / Om);

        // This is the inverse of the Lambda-CDM solver
        return (2.0 / (3.0 * H0 * std::sqrt(Ol))) *
               std::asinh(factor * std::pow(a, 1.5));
    }
}

void compute_step_factors(double t_start, double t_end, const Config& config,
                          double& drag_factor, double& expansion_factor) {
    if (!config.expanding_universe || t_end <= t_start) {
        drag_factor = 1.0;
        expansion_factor = 0.0;
        return;
    }

    const double a_start = Cosmology::get_scale_factor(t_start, config);
    const double a_end = Cosmology::get_scale_factor(t_end, config);
    if (a_start <= 0.0 || a_end <= a_start) {
        drag_factor = 1.0;
        expansion_factor = 0.0;
        return;
    }

    const double a_ratio = a_start / a_end;
    drag_factor = a_ratio * a_ratio;
    expansion_factor = 1.0 - std::pow(a_ratio, 3.0 * config.gamma - 1.0);
}

}  // namespace Cosmology
