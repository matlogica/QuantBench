// classic_onepath — the autocallable on AADC 1.x (classic, aadc::AADCFunctions
// <__m256d>), in the usage pattern of the original QuantBench bench: one path
// recorded, replayed 4 paths per call on T threads. See onepath_driver.h.
#include <aadc/idouble.h>
#include <aadc/ibool.h>
#include <aadc/aadc.h>
#include <aadc/aadc_tools.h>

#include <cstdio>
#include <memory>

#include "onepath_driver.h"

using namespace autocall;

struct Classic {
    typedef __m256d mm;
    static const char* name() { return "aadc-1.7.6.18"; }
    struct Kernel {
        std::shared_ptr<aadc::AADCFunctions<mm>> f;
        std::vector<aadc::AADCArgument> z, x;
        aadc::AADCResult pv;
        bool aad = false;
    };
    static Kernel record(bool aad, double H, double& t_rec, double& t_compile) {
        Kernel k;
        k.aad = aad;
        const double t0 = now();
        k.f = std::make_shared<aadc::AADCFunctions<mm>>();
        k.f->startRecording();
        std::vector<idouble> z(kDim, 0.0), x(kX, kX + kNIn);
        for (auto& v : z) k.z.push_back(v.markAsInputNoDiff());
        for (auto& v : x) k.x.push_back(aad ? v.markAsInput() : v.markAsInputNoDiff());
        const Market<idouble> m(x.data());
        idouble pv = onePath(m, z, H);
        k.pv = pv.markAsOutput();
        const double t1 = now();
        k.f->stopRecording();   // AADC 1.x compiles the AVX2 kernel here
        t_rec = t1 - t0;
        t_compile = now() - t1;
        return k;
    }
    typedef std::shared_ptr<aadc::AADCWorkSpace<mm>> WS;
    static WS makeWS(Kernel& k) { return WS(k.f->createWorkSpace()); }
    static void setMarket(Kernel& k, WS& ws, const double* x) {
        for (int i = 0; i < kNIn; ++i) ws->setVal(k.x[i], x[i]);
    }
    static void chunk(Kernel& k, WS& ws, const double* const z[4], bool rev, double& pv, double* g) {
        for (int j = 0; j < kDim; ++j) {
            mm v = _mm256_set_pd(z[3][j], z[2][j], z[1][j], z[0][j]);
            ws->setVal(k.z[j], v);
        }
        k.f->forward(*ws);
        pv += aadc::mmSum(ws->val(k.pv));
        if (rev) {
            ws->resetDiff();
            ws->setDiff(k.pv, 1.0);
            k.f->reverse(*ws);
            for (int i = 0; i < kNIn; ++i) g[i] += aadc::mmSum(ws->diff(k.x[i]));
        }
    }
};

int main(int argc, char** argv) {
    std::vector<uint64_t> Ns = {100000};
    std::vector<int> Ts = {1};
    int reps = 5;
    double H = 0.8;
    unsigned seed = 12345;
    std::string csv;
    parseArgs(argc, argv, Ns, Ts, reps, H, seed, csv);
    FILE* out = csv.empty() ? nullptr : std::fopen(csv.c_str(), "a");
    if (out) std::fseek(out, 0, SEEK_END);
    if (out && std::ftell(out) == 0) std::fputs(csvHeader(), out);
    runOnePath<Classic>(Ns, Ts, reps, H, seed, out);
    if (out) std::fclose(out);
    return 0;
}
