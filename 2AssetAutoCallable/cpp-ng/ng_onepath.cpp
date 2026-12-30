// ng_onepath — the autocallable on aadc-ng in the AADC 1.x usage pattern of
// the original QuantBench bench: one path recorded, compiled for the AVX2 f64
// JIT, replayed 4 paths per call (AVX2 f64 workspace) on T threads. Same
// driver and normals as classic_onepath. See onepath_driver.h.
#include <aadcNG/aadcNG.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>

using namespace aadcNG;

#include "onepath_driver.h"

using namespace autocall;

struct Ng {
    // AUTOCALL_NG_RAW=1: write the 192 normals through valp() (raw lane
    // block, no per-lane checks) instead of setVal(a, double[4]).
    static bool raw() { static const bool r = std::getenv("AUTOCALL_NG_RAW") != nullptr; return r; }
    static const char* name() { return raw() ? "aadc-ng-ae1256e6-valp" : "aadc-ng-ae1256e6"; }
    struct Kernel {
        std::shared_ptr<AADCFunctions> f;
        std::vector<AADCArgument> z, x;
        AADCResult pv;
    };
    static Kernel record(bool aad, double H, double& t_rec, double& t_compile) {
        Kernel k;
        const double t0 = now();
        k.f = std::make_shared<AADCFunctions>();
        k.f->startRecording();
        std::vector<idoubleNG> z(kDim, idoubleNG(0.0)), x(kX, kX + kNIn);
        for (auto& v : z) k.z.push_back(v.markAsInputNoDiff());
        for (auto& v : x) k.x.push_back(aad ? AADCArgument(v.markAsInput()) : AADCArgument(v.markAsInputNoDiff()));
        const Market<idoubleNG> m(x.data());
        idoubleNG pv = onePath(m, z, H);
        k.pv = pv.markAsOutput();
        k.f->stopRecording();
        const double t1 = now();
        k.f->compile(CAADNG_Backend_BinX64F64);
        t_rec = t1 - t0;
        t_compile = now() - t1;
        return k;
    }
    typedef std::shared_ptr<AADCWorkSpace<AADCAvx2F64, false>> WS;
    static WS makeWS(Kernel& k) { return k.f->createWorkSpaceAvx2F64(); }
    static void setMarket(Kernel& k, WS& ws, const double* x) {
        for (int i = 0; i < kNIn; ++i) {
            const double v[4] = {x[i], x[i], x[i], x[i]};
            ws->setVal(k.x[i], v);
        }
    }
    static void chunk(Kernel& k, WS& ws, const double* const z[4], bool rev, double& pv, double* g) {
        for (int j = 0; j < kDim; ++j) {
            const double v[4] = {z[0][j], z[1][j], z[2][j], z[3][j]};
            if (raw()) std::memcpy(ws->valp(k.z[j]), v, sizeof v);
            else ws->setVal(k.z[j], v);
        }
        k.f->forward(ws);
        for (uint32_t l = 0; l < 4; ++l) pv += ws->val(k.pv, l);
        if (rev) {
            ws->resetDiff();
            ws->setDiff(k.pv, 1.0);
            k.f->reverse(ws);
            for (int i = 0; i < kNIn; ++i)
                for (uint32_t l = 0; l < 4; ++l) g[i] += ws->diff(k.x[i], l);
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
    runOnePath<Ng>(Ns, Ts, reps, H, seed, out);
    if (out) std::fclose(out);
    return 0;
}
