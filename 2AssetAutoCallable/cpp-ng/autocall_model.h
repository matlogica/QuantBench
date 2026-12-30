// autocall_model.h — the QuantBench 2AssetAutoCallable model and payoff,
// templated on the number type so the same code records on AADC 1.x
// (idouble), on aadc-ng (idoubleNG) and runs in plain double.
//
// Include AFTER the AADC headers and their using-directives: the template
// below calls iIf unqualified and must find the library's overload.
#pragma once

#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

namespace autocall {

// ---- product + model (QuantBench values) --------------------------------
const double kA1Init = 2095.15, kA2Init = 97.82;   // S&P 500, Apple
const double kBarrier = 0.70, kNominal = 1000.0, kCoupon = 25.50;
const int kNumObs = 8, kNumSteps = 96, kDim = 2 * kNumSteps;
const double kTMax = 2.0;
const int kNIn = 6;
const double kX[kNIn] = {kA1Init, kA2Init, 0.2, 0.3, 0.6, 0.01};
const char* const kName[kNIn] = {"spot1", "spot2", "vol1", "vol2", "corr", "r"};

inline double sel(bool c, double a, double b) { return c ? a : b; }
template <class C, class T> T sel(const C& c, const T& a, const T& b) { return iIf(c, a, b); }
template <class T> T tmin(const T& a, const T& b) { return sel(a < b, a, b); }

// contLess(a, b, h): smoothed 1{a < b}; h is a recording-time constant.
template <class T> T contLess(const T& a, const T& b, double h) {
    if (h == 0) return sel(a < b, T(1.0), T(0.0));
    const T x = (b - a) / (0.02 * h);
    return 0.5 * (x / std::sqrt(1.0 + x * x) + 1.0);
}

template <class T> T coupon(const T& a1, const T& a2, double H) {
    return kCoupon * contLess(T(kBarrier), tmin(T(a1 / kA1Init), T(a2 / kA2Init)), H);
}

template <class T> T finalPrincipal(const T& a1, const T& a2, double H) {
    const T worst = tmin(T(a1 / kA1Init), T(a2 / kA2Init));
    const T above = contLess(T(kBarrier), worst, H);
    return kNominal * above + (1.0 - above) * kNominal * worst;
}

template <class T> T pathPayoff(const std::vector<T>& a1, const std::vector<T>& a2, double H) {
    T total = 0.0, alive = 1.0;
    const double h1 = H * kA1Init, h2 = H * kA2Init;
    for (int i = 0; i < kNumObs; ++i) {
        if (i == 0) {
            total = total + alive * coupon(a1[i], a2[i], H);
        } else {
            const T ac = contLess(T(kA1Init), a1[i], h1) * contLess(T(kA2Init), a2[i], h2);
            total = total + alive * (ac * kNominal + coupon(a1[i], a2[i], H));
            alive = alive * (1.0 - ac);
        }
    }
    return total + alive * finalPrincipal(a1.back(), a2.back(), H);
}

// Path-independent quantities, computed once from the 6 market inputs.
template <class T> struct Market {
    T s1, s2, drift1, drift2, vs1, vs2, rho, rhoc;
    explicit Market(const T* x) {
        const double dt = kTMax / kNumSteps, sqdt = std::sqrt(dt);
        const T &v1 = x[2], &v2 = x[3], &r = x[5];
        s1 = x[0]; s2 = x[1]; rho = x[4];
        drift1 = (r - 0.5 * v1 * v1) * dt; drift2 = (r - 0.5 * v2 * v2) * dt;
        vs1 = v1 * sqdt; vs2 = v2 * sqdt;
        rhoc = std::sqrt(1.0 - rho * rho);
    }
};

// One path's payoff from kDim standard normals z (z[2k], z[2k+1] at step k).
template <class T, class Z> T onePath(const Market<T>& m, const Z& z, double H) {
    T p1 = m.s1, p2 = m.s2;
    std::vector<T> o1(kNumObs), o2(kNumObs);
    const int per = kNumSteps / kNumObs;
    for (int k = 0; k < kNumSteps; ++k) {
        const T z1 = z[2 * k];
        const T w2 = m.rho * z1 + m.rhoc * z[2 * k + 1];
        p1 = p1 * std::exp(m.drift1 + m.vs1 * z1);
        p2 = p2 * std::exp(m.drift2 + m.vs2 * w2);
        if ((k + 1) % per == 0) { o1[(k + 1) / per - 1] = p1; o2[(k + 1) / per - 1] = p2; }
    }
    return pathPayoff(o1, o2, H);
}

// The normals of the original bench (generateNormalRandoms): std::mt19937(seed),
// std::normal_distribution, per path per step (asset 1, asset 2). Flat,
// path-major: z[path * kDim + 2 * step + asset].
inline std::vector<double> mtNormals(uint64_t n, unsigned seed) {
    std::vector<double> z(n * kDim);
    std::mt19937 gen(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (auto& v : z) v = nd(gen);
    return z;
}

// Plain-double price over the mt19937 normals (reference).
inline double plainPrice(const double* x, const std::vector<double>& z, uint64_t n, double H) {
    const Market<double> m(x);
    double s = 0;
    for (uint64_t p = 0; p < n; ++p) s += onePath(m, z.data() + p * kDim, H);
    return s / n;
}

}  // namespace autocall
