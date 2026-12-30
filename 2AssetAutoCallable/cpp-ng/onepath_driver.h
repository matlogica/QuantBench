// onepath_driver.h — the AADC 1.x usage pattern of the original QuantBench
// bench: record ONE path as a kernel (192 normals as no-diff inputs + 6
// market inputs), then replay it over all paths, 4 paths per call (AVX2,
// 4 x double), on T std::threads, each with its own workspace. The library
// is plugged in through an adapter `Lib`:
//
//   struct Lib {
//       static const char* name();
//       struct Kernel;                                  // recorded tape + handles
//       static Kernel record(bool aad, double H, double& t_rec, double& t_compile);
//       struct WS;                                      // one thread's workspace
//       static WS makeWS(Kernel&);
//       static void setMarket(Kernel&, WS&, const double* x);
//       // paths z[0..3] (kDim normals each): adds the 4 payoffs to pv and,
//       // when rev, the 4 lanes' adjoints of the 6 market inputs to g.
//       static void chunk(Kernel&, WS&, const double* const z[4], bool rev, double& pv, double* g);
//   };
//
// Same normals (mt19937), same arithmetic, same lanes and threads for every
// library, so the timings compare the libraries, not the setups.
#pragma once

#include "autocall_model.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>

namespace autocall {

inline double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
inline double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v.empty() ? 0 : v[v.size() / 2];
}

struct OnePathResult { double pv = 0, g[kNIn] = {0}; };

// Price (and greeks when rev) over n paths (n a multiple of 4) on T threads.
template <class Lib>
OnePathResult replayAll(typename Lib::Kernel& k, std::vector<typename Lib::WS>& ws, const std::vector<double>& z,
                        uint64_t n, int T, bool rev) {
    const uint64_t chunks = n / 4;
    std::vector<OnePathResult> part(T);
    auto work = [&](int t) {
        const uint64_t c0 = chunks * t / T, c1 = chunks * (t + 1) / T;
        OnePathResult& o = part[t];
        for (uint64_t c = c0; c < c1; ++c) {
            const double* zz[4];
            for (int l = 0; l < 4; ++l) zz[l] = z.data() + (4 * c + l) * kDim;
            Lib::chunk(k, ws[t], zz, rev, o.pv, o.g);
        }
    };
    if (T == 1) work(0);
    else {
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) th.emplace_back(work, t);
        for (auto& t : th) t.join();
    }
    OnePathResult r;
    for (const auto& p : part) {
        r.pv += p.pv;
        for (int i = 0; i < kNIn; ++i) r.g[i] += p.g[i];
    }
    r.pv /= n;
    for (int i = 0; i < kNIn; ++i) r.g[i] /= n;
    return r;
}

// One row per (n, T): record + compile once per n, then median of reps.
template <class Lib>
int runOnePath(const std::vector<uint64_t>& Ns, const std::vector<int>& Ts, int reps, double H, unsigned seed,
               FILE* csv) {
    std::printf("%s one-path kernel, AVX2 4 x f64, mt19937 seed %u, H=%g, reps %d\n", Lib::name(), seed, H, reps);
    double trn, tcn, tra, tca;
    typename Lib::Kernel kn = Lib::record(false, H, trn, tcn);
    typename Lib::Kernel ka = Lib::record(true, H, tra, tca);
    std::printf("  record nv %.2f ms + compile %.2f ms;  record aad %.2f ms + compile %.2f ms\n", 1e3 * trn,
                1e3 * tcn, 1e3 * tra, 1e3 * tca);
    for (uint64_t n : Ns) {
        const double tg = now();
        const std::vector<double> z = mtNormals(n, seed);
        const double tgen = now() - tg;
        const double ref = n <= 100000 ? plainPrice(kX, z, n, H) : NAN;
        for (int T : Ts) {
            std::vector<typename Lib::WS> wn, wa;
            for (int t = 0; t < T; ++t) {
                wn.push_back(Lib::makeWS(kn)); Lib::setMarket(kn, wn.back(), kX);
                wa.push_back(Lib::makeWS(ka)); Lib::setMarket(ka, wa.back(), kX);
            }
            replayAll<Lib>(kn, wn, z, n, T, false);   // warm-up
            replayAll<Lib>(ka, wa, z, n, T, true);
            std::vector<double> a, b, c;
            OnePathResult r, rp;
            for (int k = 0; k < reps; ++k) {
                double t0 = now(); rp = replayAll<Lib>(kn, wn, z, n, T, false); a.push_back(now() - t0);
                t0 = now(); replayAll<Lib>(ka, wa, z, n, T, false); b.push_back(now() - t0);
                t0 = now(); r = replayAll<Lib>(ka, wa, z, n, T, true); c.push_back(now() - t0);
            }
            std::printf("  N=%-8llu T=%-2d fwd nv %9.3f  fwd aad %9.3f  fwd+rev %9.3f ms   pv %.8f (plain %.8f)  "
                        "greeks",
                        (unsigned long long)n, T, 1e3 * median(a), 1e3 * median(b), 1e3 * median(c), rp.pv, ref);
            for (int i = 0; i < kNIn; ++i) std::printf(" %.8g", r.g[i]);
            std::printf("\n");
            if (csv)
                std::fprintf(csv, "%s,onepath-mt,avx2-f64,%llu,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.10f,%.10g,"
                                  "%.10g,%.10g,%.10g,%.10g,%.10g\n",
                             Lib::name(), (unsigned long long)n, T, 1e3 * trn, 1e3 * tcn, 1e3 * tra, 1e3 * tca,
                             1e3 * tgen, 1e3 * median(a), 1e3 * median(b), 1e3 * median(c), rp.pv, r.g[0], r.g[1],
                             r.g[2], r.g[3], r.g[4], r.g[5]);
        }
    }
    return 0;
}

inline const char* csvHeader() {
    return "lib,mode,engine,n,threads,rec_nv_ms,compile_nv_ms,rec_aad_ms,compile_aad_ms,rng_ms,fwd_nv_ms,fwd_aad_ms,"
           "fwdrev_aad_ms,price,d_spot1,d_spot2,d_vol1,d_vol2,d_corr,d_r\n";
}

// --n 1000,... --threads 1,8 --reps 5 --H 0.8 --seed 12345 --csv file
inline void parseArgs(int argc, char** argv, std::vector<uint64_t>& Ns, std::vector<int>& Ts, int& reps, double& H,
                      unsigned& seed, std::string& csv) {
    auto split = [](const std::string& s) {
        std::vector<std::string> o;
        size_t p = 0;
        while (p <= s.size()) {
            const size_t q = s.find(',', p);
            const std::string t = s.substr(p, q == std::string::npos ? std::string::npos : q - p);
            if (!t.empty()) o.push_back(t);
            if (q == std::string::npos) break;
            p = q + 1;
        }
        return o;
    };
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const std::string v = i + 1 < argc ? argv[i + 1] : "";
        if (a == "--n") { Ns.clear(); for (auto& t : split(v)) Ns.push_back(std::stoull(t)); ++i; }
        else if (a == "--threads") { Ts.clear(); for (auto& t : split(v)) Ts.push_back(std::stoi(t)); ++i; }
        else if (a == "--reps") { reps = std::stoi(v); ++i; }
        else if (a == "--H") { H = std::stod(v); ++i; }
        else if (a == "--seed") { seed = (unsigned)std::stoul(v); ++i; }
        else if (a == "--csv") { csv = v; ++i; }
    }
}

}  // namespace autocall
