// ladder_sweep — regenerates the AAD columns of the QuantBench
// 2AssetAutoCallable ladder CSVs (results/sensitivity_results_*.csv) on an
// aadc-ng loop engine (CPU AVX2 f64/f32 JIT or GPU).
//
// Same as the original cpp/2asset_autocall.cpp (calculateSensitivitiesWithFixedRandomsAADC):
//  - the original std::mt19937 normals (seed 12345; the "-noisy" ladders draw
//    fresh normals at every ladder point, seed 12345 + 17 i), here passed to
//    one aadcNG::loopReduce as data samples;
//  - 50 ladder points per ladder, value = base * (0.5 + i / 50);
//  - per point 5 forward + reverse passes: base (price + AAD greeks) and spot1 /
//    spot2 bumped up and down 5%; gamma = central difference of the AAD deltas.
// The smoothing parameter is a recording-time constant, so one tape per
// (N, smoothing); the "-noisy" ladders use a second tape whose samples are
// replaced per point with aadcNG::setLoopSamples (no new recording).
//
// Output (one line per ladder point, appended, flushed):
//   engine,ladder,smoothing,n,point,value,time_s,price,dPricedVol1,dPricedVol2,
//   dPricedCorr,dPricedSpot1,dPricedSpot2,gamma_spot1,gamma_spot2
// time_s = wall time of the 5 forward + reverse passes (the original's
// aadc_price_time / aadc_risk_time). For a "-noisy" point it includes the
// first replay after new samples (a GPU uploads them then), not their
// generation. A rerun skips (ladder, smoothing, n) blocks already complete.
//
// Usage: ladder_sweep --engine x64f64|x64f32|nvf32|... --out file.csv
//                     [--threads T] [--jobs N:s,N:s,...] [--gen-threads G]

#include <aadcNG/aadcNG.h>

#include <cstdio>
#include <cstdlib>
#include <deque>
#include <future>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace aadcNG;

#include "onepath_driver.h"   // now(), autocall model

using namespace autocall;

namespace {

const int kPoints = 50;
const unsigned kSeed = 12345;
const double kSpotBumpPct = 5.0;   // the original AADC gamma bump
const char* const kLadders[] = {"spot1", "spot2", "vol1", "vol2", "corr"};
const int kLadderIn[] = {0, 1, 2, 3, 4};   // index into kX

struct Tape {
    std::shared_ptr<AADCFunctions> f;
    std::vector<AADCArgument> in;
    AADCResult pv;
    std::string path;
};

Tape record(const std::vector<std::vector<double>>& z, double H) {
    Tape t;
    t.f = std::make_shared<AADCFunctions>();
    t.f->startRecording();
    std::vector<idoubleNG> x(kX, kX + kNIn);
    for (auto& v : x) t.in.push_back(v.markAsInput());
    const Market<idoubleNG> m(x.data());
    idoubleNG pv = loopReduce("autocall", samples(z),
                              [&](const std::vector<idoubleNG>& zz) { return onePath(m, zz, H); }, Mean);
    t.pv = pv.markAsOutput();
    t.f->stopRecording();
    t.path = blockPath(*t.f, findBlock(*t.f, "autocall"));
    return t;
}

struct Row { double price, g[kNIn], gamma1, gamma2, time; };

template <class WS>
Row point(Tape& t, WS& ws, const double* x) {
    const double b1 = x[0] * kSpotBumpPct / 100, b2 = x[1] * kSpotBumpPct / 100;
    Row r{};
    double d1u = 0, d1d = 0, d2u = 0, d2d = 0;
    const double t0 = now();
    for (int s = 0; s < 5; ++s) {   // 0 base, 1 spot1 up, 2 spot2 up, 3 spot1 down, 4 spot2 down
        for (int i = 0; i < kNIn; ++i) ws->setVal(t.in[i], x[i]);
        if (s == 1) ws->setVal(t.in[0], x[0] + b1);
        if (s == 2) ws->setVal(t.in[1], x[1] + b2);
        if (s == 3) ws->setVal(t.in[0], x[0] - b1);
        if (s == 4) ws->setVal(t.in[1], x[1] - b2);
        t.f->forward(ws);
        if (s == 0) r.price = ws->val(t.pv);
        ws->setDiff(t.pv, 1.0);
        t.f->reverse(ws);
        if (s == 0) for (int i = 0; i < kNIn; ++i) r.g[i] = ws->diff(t.in[i]);
        if (s == 1) d1u = ws->diff(t.in[0]);
        if (s == 2) d2u = ws->diff(t.in[1]);
        if (s == 3) d1d = ws->diff(t.in[0]);
        if (s == 4) d2d = ws->diff(t.in[1]);
    }
    r.time = now() - t0;
    r.gamma1 = (d1u - d1d) / (2 * b1);
    r.gamma2 = (d2u - d2d) / (2 * b2);
    return r;
}

void scenario(int ladder, int i, double* x) {
    for (int k = 0; k < kNIn; ++k) x[k] = kX[k];
    x[kLadderIn[ladder]] = kX[kLadderIn[ladder]] * (0.5 + double(i) / kPoints);
}

std::vector<std::vector<double>> nest(const std::vector<double>& flat, uint64_t n) {
    std::vector<std::vector<double>> z(n);
    for (uint64_t p = 0; p < n; ++p) z[p].assign(flat.begin() + p * kDim, flat.begin() + (p + 1) * kDim);
    return z;
}

std::string key(const std::string& ladder, double H, uint64_t n) {
    char b[96];
    std::snprintf(b, sizeof b, "%s|%g|%llu", ladder.c_str(), H, (unsigned long long)n);
    return b;
}

std::vector<std::string> split(const std::string& s, char c) {
    std::vector<std::string> o;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, c);) if (!t.empty()) o.push_back(t);
    return o;
}

int engineId(const std::string& name, bool& gpu) {
    const std::map<std::string, std::pair<int, bool>> m = {
        {"cpu", {0, false}}, {"x64f64", {CAADNG_Backend_BinX64F64, false}},
        {"x64f32", {CAADNG_Backend_BinX64F32, false}}, {"ptxf32", {CAADNG_Backend_PtxF32, true}},
        {"nvf32", {CAADNG_Backend_BinNvF32, true}}, {"nvf32fast", {CAADNG_Backend_BinNvF32Fast, true}}};
    auto it = m.find(name);
    if (it != m.end()) { gpu = it->second.second; return it->second.first; }
    const TargetInfo t = checkTarget(parseTarget(name), CAADNG_TargetUse_LoopEngine);
    if (!t.available()) throw std::runtime_error(name + ": " + t.reason);
    gpu = t.device != "host";
    return (int)t.target.code();
}

}  // namespace

int main(int argc, char** argv) {
    std::string engine = "x64f64", out;
    int threads = 1, genThreads = 4;
    std::vector<std::pair<uint64_t, double>> jobs;
    for (uint64_t n : {10000ull, 50000ull, 100000ull, 500000ull, 1000000ull})
        for (double H : {0.0, 0.1, 0.4, 0.8, 1.6, 2.4, 3.5}) jobs.push_back({n, H});
    jobs.push_back({10000000ull, 0.8});   // the original's 10M reference
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&] { return std::string(i + 1 < argc ? argv[++i] : ""); };
        if (a == "--engine") engine = next();
        else if (a == "--out") out = next();
        else if (a == "--threads") threads = std::stoi(next());
        else if (a == "--gen-threads") genThreads = std::stoi(next());
        else if (a == "--jobs") {
            jobs.clear();
            for (auto& j : split(next(), ',')) {
                auto p = split(j, ':');
                jobs.push_back({std::stoull(p[0]), std::stod(p[1])});
            }
        } else { std::fprintf(stderr, "unknown arg %s\n", a.c_str()); return 2; }
    }
    if (out.empty()) { std::fprintf(stderr, "--out file.csv required\n"); return 2; }
    if (threads > 1) setThreadPoolSize(threads);
    bool gpu = false;
    const int id = engineId(engine, gpu);

    // Resume: count the rows already written per (ladder, smoothing, n).
    std::map<std::string, int> done;
    if (FILE* in = std::fopen(out.c_str(), "r")) {
        char line[1024];
        while (std::fgets(line, sizeof line, in)) {
            auto c = split(line, ',');
            if (c.size() > 4 && c[0] == engine) done[key(c[1], std::stod(c[2]), std::stoull(c[3]))]++;
        }
        std::fclose(in);
    }
    FILE* o = std::fopen(out.c_str(), "a");
    std::fseek(o, 0, SEEK_END);
    if (std::ftell(o) == 0)
        std::fprintf(o, "engine,ladder,smoothing,n,point,value,time_s,price,dPricedVol1,dPricedVol2,dPricedCorr,"
                        "dPricedSpot1,dPricedSpot2,gamma_spot1,gamma_spot2\n");
    auto emit = [&](const std::string& ladder, double H, uint64_t n, int i, double v, const Row& r) {
        std::fprintf(o, "%s,%s,%g,%llu,%d,%.17g,%.6f,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                     engine.c_str(), ladder.c_str(), H, (unsigned long long)n, i, v, r.time, r.price, r.g[2], r.g[3],
                     r.g[4], r.g[0], r.g[1], r.gamma1, r.gamma2);
        std::fflush(o);
    };
    auto complete = [&](const std::string& ladder, double H, uint64_t n) {
        auto it = done.find(key(ladder, H, n));
        return it != done.end() && it->second >= kPoints;
    };

    std::printf("ladder_sweep: engine %s (id %d%s), threads %d, %zu jobs\n", engine.c_str(), id, gpu ? ", GPU" : "",
                threads, jobs.size());
    std::map<uint64_t, std::vector<double>> byN;
    for (auto& j : jobs) byN[j.first].push_back(j.second);

    for (auto& [n, Hs] : byN) {
        double t0 = now();
        const std::vector<double> flat0 = mtNormals(n, kSeed);
        const auto z0 = nest(flat0, n);
        std::printf("\n== N=%llu  normals %.1f s\n", (unsigned long long)n, now() - t0);

        // Same-seed ladders: one tape per smoothing, samples never change.
        for (double H : Hs) {
            bool need = false;
            for (auto* l : kLadders) need |= !complete(l, H, n);
            if (!need) continue;
            t0 = now();
            Tape t = record(z0, H);
            const double tr = now() - t0;
            t0 = now();
            t.f->compile({{"*", id}});
            auto ws = t.f->createWorkSpaceScalarF64();
            std::printf("  H=%g fixed: record %.1f s, compile %.3f s\n", H, tr, now() - t0);
            for (int l = 0; l < 5; ++l) {
                if (complete(kLadders[l], H, n)) continue;
                t0 = now();
                for (int i = 0; i < kPoints; ++i) {
                    double x[kNIn];
                    scenario(l, i, x);
                    emit(kLadders[l], H, n, i, x[kLadderIn[l]], point(t, ws, x));
                }
                std::printf("    %-6s %.2f s\n", kLadders[l], now() - t0);
            }
            std::fflush(stdout);
        }

        // Noisy ladders: one tape per smoothing; per point i, the normals of
        // seed 12345 + 17 i (generated ahead on genThreads) replace the samples.
        std::vector<double> needH;
        for (double H : Hs) {
            bool need = false;
            for (auto* l : kLadders) need |= !complete(std::string(l) + "-noisy", H, n);
            if (need) needH.push_back(H);
        }
        if (needH.empty()) continue;
        std::vector<Tape> tapes;
            t0 = now();
        for (double H : needH) {
            tapes.push_back(record(z0, H));
            tapes.back().f->compile({{"*", id}});
        }
        std::vector<decltype(tapes[0].f->createWorkSpaceScalarF64())> wss;
        for (auto& t : tapes) wss.push_back(t.f->createWorkSpaceScalarF64());
        std::printf("  noisy: %zu tapes recorded + compiled %.1f s\n", tapes.size(), now() - t0);
        std::deque<std::future<std::vector<double>>> ahead;
        int nextGen = 1;
        auto fill = [&] {
            while (nextGen < kPoints && (int)ahead.size() < genThreads) {
                const unsigned seed = kSeed + 17u * nextGen++;
                ahead.push_back(std::async(std::launch::async, [n, seed] { return mtNormals(n, seed); }));
            }
        };
        double tWait = 0, tSet = 0;
        const double tNoisy = now();
        for (int i = 0; i < kPoints; ++i) {
            std::vector<double> zi;
            fill();
            if (i > 0) {
                t0 = now();
                zi = ahead.front().get();
                ahead.pop_front();
                tWait += now() - t0;
                fill();
            }
            const std::vector<double>& z = i == 0 ? flat0 : zi;
            for (size_t h = 0; h < tapes.size(); ++h) {
                t0 = now();
                setLoopSamples(*tapes[h].f, tapes[h].path, z.data(), n, kDim);
                tSet += now() - t0;
                for (int l = 0; l < 5; ++l) {
                    const std::string ladder = std::string(kLadders[l]) + "-noisy";
                    if (complete(ladder, needH[h], n)) continue;
                    double x[kNIn];
                    scenario(l, i, x);
                    emit(ladder, needH[h], n, i, x[kLadderIn[l]], point(tapes[h], wss[h], x));
                }
            }
        }
        std::printf("  noisy: %.1f s (waiting for normals %.1f s, setLoopSamples %.1f s)\n", now() - tNoisy, tWait,
                    tSet);
        std::fflush(stdout);
    }
    std::fclose(o);
    return 0;
}
