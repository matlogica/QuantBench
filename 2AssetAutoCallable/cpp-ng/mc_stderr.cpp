// mc_stderr — Monte Carlo standard error of the autocallable price (plain
// double, mt19937 normals of the original bench), to compare the f32 engines'
// rounding error with the statistical error of the estimate itself.
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "autocall_model.h"

using namespace autocall;

int main(int argc, char** argv) {
    const uint64_t n = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 100000;
    const std::vector<double> z = mtNormals(n, 12345);
    const Market<double> m(kX);
    double s = 0, s2 = 0;
    for (uint64_t p = 0; p < n; ++p) {
        const double v = onePath(m, z.data() + p * kDim, 0.8);
        s += v;
        s2 += v * v;
    }
    const double mean = s / n, var = s2 / n - mean * mean, se = std::sqrt(var / n);
    std::printf("N=%llu price %.8f  payoff stdev %.4f  MC std error %.5f  (relative %.2e)\n", (unsigned long long)n,
                mean, std::sqrt(var), se, se / mean);
    return 0;
}
