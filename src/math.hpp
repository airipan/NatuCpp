// Helpers shared by the model. Sums run left to right from 0.0, as in NatuPy, and the build
// turns off fused multiply-add, so that the results match the original to the last digits.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "natucpp/natucpp.hpp"

#ifdef __FAST_MATH__
#error "NatuCpp relies on NaN and infinity checks: build it without -ffast-math"
#endif

namespace natu::detail {

inline double dot(const double* a, const double* b, std::size_t n) {
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) sum += a[i] * b[i];
    return sum;
}

template <std::size_t N>
double dot(const std::array<double, N>& a, const std::array<double, N>& b) {
    return dot(a.data(), b.data(), N);
}

// out[o] = sum of x[j] * w[j * M + o]. Walking w in storage order lets the compiler add the
// outputs side by side.
template <std::size_t M>
std::array<double, M> weighted_sums(const double* w, const double* x, std::size_t n) {
    std::array<double, M> out{};
    for (std::size_t j = 0; j < n; ++j, w += M)
        for (std::size_t o = 0; o < M; ++o) out[o] += x[j] * w[o];
    return out;
}

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Smooth limiter: x for small x, +-1 for large x.
inline double saturate(double x) { return x / std::sqrt(1.0 + x * x); }

// Smooth max(x, 0) with corner width w.
inline double hinge(double x, double w) { return 0.5 * (x + std::sqrt(x * x + w * w)); }
inline double hinge_slope(double x, double w) {
    return 0.5 * (1.0 + x / std::sqrt(x * x + w * w));
}

// First-order lag, exact for an input that is linear from u0 to u1 during dt.
template <std::size_t N>
std::array<double, N> lag(const std::array<double, N>& y, const std::array<double, N>& u0,
                          const std::array<double, N>& u1, double dt, double tau) {
    const double q = dt / tau, e = std::exp(-q), m = -std::expm1(-q) / q;
    std::array<double, N> out;
    for (std::size_t i = 0; i < N; ++i) out[i] = e * y[i] + (m - e) * u0[i] + (1.0 - m) * u1[i];
    return out;
}

}  // namespace natu::detail
