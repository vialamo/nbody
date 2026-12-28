#pragma once
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp declare target
#endif

namespace Kernels {

#ifdef USE_DUAL_METRIC_MFM

// Dimensionless 1D variance <dx^2> / h^2 of the 3D cubic spline on [0, h]
// ie mean squared spread along one axis for the 3D cubic spline on [0, h]:
//   <dx^2> = (1/3) * <r^2>
//          = (1/3) * integral[0,h]{ r^2 * W(r, h) * (4 * pi * r^2 dr)}
//          = (3 / 40) * h^2 = 0.075 * h^2
constexpr double CUBIC_SPLINE_AXIS_VARIANCE = 3.0 / 40.0;  // 0.075
#endif

// --------------------------------------------------------------------------------
// Cubic Spline Kernel (Monaghan 1992)
// Support radius is 1h. Returns W (value) and dWdh
// --------------------------------------------------------------------------------
inline void cubic_spline(double r, double h, double& W, double& dWdh) {
    double q = r / h;
    double h3 = h * h * h;
    double norm = 8.0 / (M_PI * h3);  // 3D normalization for 1h support radius
    double dWdr = 0.0;

    if (q < 0.5) {
        W = norm * (1.0 - 6.0 * q * q + 6.0 * q * q * q);
        dWdr = norm * (-12.0 * q + 18.0 * q * q) / h;
    } else if (q < 1.0) {
        double diff = 1.0 - q;
        W = norm * 2.0 * diff * diff * diff;
        dWdr = norm * -6.0 * diff * diff / h;
    } else {
        W = 0.0;
        dWdr = 0.0;
    }

    dWdh = -(3.0 / h) * W - q * dWdr;
}

// --------------------------------------------------------------------------------
// Simplified Cubic Spline (Value Only)
// --------------------------------------------------------------------------------
inline void cubic_spline_value(double r, double h, double& W) {
    double q = r / h;
    double norm = 8.0 / (M_PI * h * h * h);
    if (q < 0.5) {
        W = norm * (1.0 - 6.0 * q * q + 6.0 * q * q * q);
    } else if (q < 1.0) {
        double diff = 1.0 - q;
        W = norm * 2.0 * diff * diff * diff;
    } else {
        W = 0.0;
    }
}

// --------------------------------------------------------------------------------
// Cubic Spline Spatial Derivative Only
// Returns the dW/dr spatial gradient for SPH fallbacks
// --------------------------------------------------------------------------------
inline double cubic_spline_gradient(double r, double h) {
    if (r >= h) {
        return 0.0;
    }

    double q = r / h;
    double h3 = h * h * h;
    double norm = 8.0 / (M_PI * h3);

    if (q < 0.5) {
        return norm * (-12.0 * q + 18.0 * q * q) / h;
    } else {
        double diff = 1.0 - q;
        return norm * (-6.0 * diff * diff) / h;
    }
}

// --------------------------------------------------------------------------------
// Adaptive Gravitational Softening Kernel (GIZMO / Price & Monaghan 2007)
// Returns the modified 1/r^2 force factor
// --------------------------------------------------------------------------------
inline double gravity_derivatives(double r, double h) {
    double q = r / h;
    double q2 = q * q;
    double q3 = q2 * q;
    double q4 = q2 * q2;

    double h2 = h * h;

    double dphi_dr;
    if (q < 0.5) {
        dphi_dr = (1.0 / h2) * (10.6666666667 * q - 38.4 * q3 + 32.0 * q4);
    } else if (q < 1.0) {
        dphi_dr = (1.0 / h2) * (-(1.0 / 15.0) / q2 + (64.0 / 3.0) * q -
                                48.0 * q2 + 38.4 * q3 - (32.0 / 3.0) * q4);
    } else {
        dphi_dr = 1.0 / (r * r);
    }
    return dphi_dr;
}

// --------------------------------------------------------------------------------
// Softening Length Derivative of Gravitational Potential (Price & Monaghan
// 2007) Returns d(phi)/dh >= 0 for 1h support cubic spline (0 for r >= h)
// --------------------------------------------------------------------------------
inline double gravity_dphi_dh(double r, double h) {
    if (r >= h) {
        return 0.0;
    }

    double q = r / h;
    double q2 = q * q;
    double q3 = q2 * q;
    double q4 = q2 * q2;
    double q5 = q4 * q;
    double inv_h2 = 1.0 / (h * h);

    if (q < 0.5) {
        return inv_h2 * (2.8 - 16.0 * q2 + 48.0 * q4 - 38.4 * q5);
    } else {
        return inv_h2 * (3.2 - 32.0 * q2 + 64.0 * q3 - 48.0 * q4 + 12.8 * q5);
    }
}

}  // namespace Kernels

#if defined(USE_GPU) && defined(ENABLE_GPU_TARGET)
#pragma omp end declare target
#endif
