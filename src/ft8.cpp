// FT8 receive; see ft8.h. Derived from WSJT-X (GPL-3.0); WSJT-X and its modes are Copyright (C) 2001-2026 by Joseph
// Taylor, K1JT, and other members of the WSJT Development Group.
#include "ft8.h"

#include "Ft8Pack77.h"
#include "dsp.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <cstring>
#include <mutex>
#include <numeric>
#include <thread>

namespace dec {
namespace {

constexpr int NMAX = 180000, NSPS = 1920, NN = 79, NFFT1 = 3840, NH1 = 1920, NSTEP = 480, NHSYM = 372, JZ = 62;
constexpr int NP2 = 2812, NBIG = 192000, NFFT2 = 3200, NFRAME = NSPS * NN;
constexpr int icos7[7] = {3, 1, 4, 0, 6, 5, 2};
constexpr int gray[8] = {0, 1, 3, 2, 5, 6, 4, 7};
constexpr float kDf = 12000.f / NFFT1, kTstep = NSTEP / 12000.f;

int nint(double x) { return int(std::lround(x)); }

struct Cand {
    float hz, dt, sync;
};

// ---- candidates (sync8.f90) ----------------------------------------------------------------------------------------

struct Spectrum {
    std::vector<float> s;      // s[(m-1)*NH1 + (i-1)], bin i (3.125 Hz), quarter-symbol step m
    std::vector<float> noise;  // per bin: the noise variance of one input sample
    float at(int i, int m) const { return s[size_t(m - 1) * NH1 + (i - 1)]; }
};

Spectrum spectrum(const float* dd)
{
    Spectrum sp;
    sp.s.assign(size_t(NH1) * NHSYM, 0.f);
    std::vector<float> x(NFFT1);
    std::vector<cf> cx(NFFT1 / 2 + 1);
    for (int j = 1; j <= NHSYM; ++j) {
        const int ia = (j - 1) * NSTEP;
        for (int i = 0; i < NSPS; ++i) x[i] = dd[ia + i] / 300.f;
        std::fill(x.begin() + NSPS, x.end(), 0.f);
        fftr(x.data(), NFFT1, cx.data());
        for (int i = 1; i <= NH1; ++i) sp.s[size_t(j - 1) * NH1 + (i - 1)] = std::norm(cx[i]);
    }
    // Noise: the 10% point over time of each bin, as an exponential variable's mean; then the 30% point of those
    // within 300 Hz, so that a station, which fills its own 50 Hz, does not count as noise.
    std::vector<float> q(NH1), col(NHSYM);
    for (int i = 1; i <= NH1; ++i) {
        for (int m = 1; m <= NHSYM; ++m) col[m - 1] = sp.at(i, m);
        std::nth_element(col.begin(), col.begin() + NHSYM / 10, col.end());
        q[i - 1] = col[NHSYM / 10] / 0.10536f * 90000.f / NSPS;
    }
    sp.noise.resize(NH1);
    std::vector<float> w;
    for (int i = 0; i < NH1; ++i) {
        w.clear();
        for (int k = std::max(0, i - 96); k <= std::min(NH1 - 1, i + 96); ++k) w.push_back(q[k]);
        std::nth_element(w.begin(), w.begin() + w.size() * 3 / 10, w.end());
        sp.noise[i] = w[w.size() * 3 / 10];
    }
    return sp;
}

std::vector<Cand> candidates(const Spectrum& sp, int nfa, int nfb, float syncmin, int nfqso, int maxcand)
{
    const int ia = std::max(1, nint(nfa / kDf)), ib = nint(nfb / kDf);
    const int jstrt = int(0.5f / kTstep);
    const int iz = ib - ia + 1;
    if (iz < 1) return {};
    std::vector<float> red(NH1 + 1, 0.f), red2(NH1 + 1, 0.f);
    std::vector<int> jpeak(NH1 + 1, 0), jpeak2(NH1 + 1, 0);
    std::vector<float> row(2 * JZ + 1);
    for (int i = ia; i <= ib; ++i) {
        for (int j = -JZ; j <= JZ; ++j) {
            float ta = 0, tb = 0, tc = 0, t0a = 0, t0b = 0, t0c = 0;
            for (int n = 0; n <= 6; ++n) {
                const int m = j + jstrt + 4 * n;
                auto all = [&](int mm) {
                    float t = 0;
                    for (int q = 0; q <= 6; ++q) t += sp.at(i + 2 * q, mm);
                    return t;
                };
                if (m >= 1 && m <= NHSYM) {
                    ta += sp.at(i + 2 * icos7[n], m);
                    t0a += all(m);
                }
                tb += sp.at(i + 2 * icos7[n], m + 144);
                t0b += all(m + 144);
                if (m + 288 <= NHSYM) {
                    tc += sp.at(i + 2 * icos7[n], m + 288);
                    t0c += all(m + 288);
                }
            }
            float t = ta + tb + tc, t0 = (t0a + t0b + t0c - t) / 6.f;
            const float abc = t / t0;
            t = tb + tc;
            t0 = (t0b + t0c - t) / 6.f;
            const float bc = t / t0;
            row[j + JZ] = std::max(abc, bc);
        }
        int b1 = -13, b2 = -JZ;
        for (int j = -13; j <= 13; ++j)
            if (row[j + JZ] > row[b1 + JZ]) b1 = j;
        for (int j = -JZ; j <= JZ; ++j)
            if (row[j + JZ] > row[b2 + JZ]) b2 = j;
        jpeak[i] = b1;
        red[i] = row[b1 + JZ];
        jpeak2[i] = b2;
        red2[i] = row[b2 + JZ];
    }
    std::vector<int> o1(iz), o2(iz);
    std::iota(o1.begin(), o1.end(), 0);
    std::iota(o2.begin(), o2.end(), 0);
    std::stable_sort(o1.begin(), o1.end(), [&](int a, int b) { return red[ia + a] < red[ia + b]; });
    std::stable_sort(o2.begin(), o2.end(), [&](int a, int b) { return red2[ia + a] < red2[ia + b]; });
    const int npct = nint(0.40 * iz);
    if (npct < 1) return {};
    const float base = red[ia + o1[npct - 1]], base2 = red2[ia + o2[npct - 1]];
    for (int i = ia; i <= ib; ++i) {
        red[i] /= base;
        red2[i] /= base2;
    }
    std::vector<Cand> c0;
    for (int i = 1; i <= std::min(1000, iz); ++i) {
        const int n = ia + o1[iz - i];
        if (int(c0.size()) >= 1000) break;
        if (red[n] >= syncmin && !std::isnan(red[n])) c0.push_back({n * kDf, (jpeak[n] - 0.5f) * kTstep, red[n]});
        if (jpeak2[n] == jpeak[n]) continue;
        if (int(c0.size()) >= 1000) break;
        if (red2[n] >= syncmin && !std::isnan(red2[n])) c0.push_back({n * kDf, (jpeak2[n] - 0.5f) * kTstep, red2[n]});
    }
    for (size_t i = 1; i < c0.size(); ++i)
        for (size_t j = 0; j < i; ++j) {
            const float fd = std::fabs(c0[i].hz) - std::fabs(c0[j].hz), td = std::fabs(c0[i].dt - c0[j].dt);
            if (std::fabs(fd) < 4.f && td < 0.04f) {
                if (c0[i].sync >= c0[j].sync) c0[j].sync = 0;
                else c0[i].sync = 0;
            }
        }
    std::vector<int> ord(c0.size());
    std::iota(ord.begin(), ord.end(), 0);
    std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return c0[a].sync < c0[b].sync; });
    std::vector<Cand> out;
    for (auto& c : c0)
        if (std::fabs(c.hz - nfqso) <= 10.f && c.sync >= syncmin) {
            out.push_back(c);
            c.sync = 0;
        }
    for (int i = int(ord.size()) - 1; i >= 0; --i) {
        const Cand& c = c0[ord[i]];
        if (c.sync >= syncmin) {
            out.push_back(c);
            if (int(out.size()) >= maxcand) break;
        }
    }
    return out;
}

// ---- down-conversion and fine sync (ft8_downsample.f90, sync8d.f90) -------------------------------------------------

struct Big {
    std::vector<cf> cx;   // NBIG/2+1 bins of the slot
    explicit Big(const float* dd)
    {
        std::vector<float> x(NBIG, 0.f);
        std::memcpy(x.data(), dd, NMAX * sizeof(float));
        cx.resize(NBIG / 2 + 1);
        fftr(x.data(), NBIG, cx.data());
    }
};

void downsample(const Big& b, double f0, cf* c1)
{
    static const auto taper = [] {
        std::array<float, 101> t{};
        for (int i = 0; i <= 100; ++i) t[i] = 0.5f * (1 + std::cos(i * M_PI / 100));
        return t;
    }();
    const double df = 12000.0 / NBIG, baud = 12000.0 / NSPS;
    const int i0 = nint(f0 / df), it = std::min(nint((f0 + 8.5 * baud) / df), NBIG / 2),
              ib = std::max(1, nint((f0 - 1.5 * baud) / df));
    std::vector<cf> t(NFFT2, cf(0, 0));
    int k = 0;
    for (int i = ib; i <= it && k < NFFT2; ++i) t[k++] = b.cx[i];
    for (int i = 0; i <= 100; ++i) t[i] *= taper[100 - i];
    for (int i = 0; i <= 100; ++i) t[k - 1 - 100 + i] *= taper[i];
    const int sh = ((i0 - ib) % NFFT2 + NFFT2) % NFFT2;
    for (int m = 0; m < NFFT2; ++m) c1[m] = t[(m + sh) % NFFT2];
    fftc(c1, NFFT2, false);
    const float fac = float(1.0 / std::sqrt(double(NBIG) * NFFT2));
    for (int m = 0; m < NFFT2; ++m) c1[m] *= fac;
}

const std::array<std::array<cf, 32>, 7>& csync()
{
    static const auto c = [] {
        std::array<std::array<cf, 32>, 7> a{};
        for (int i = 0; i < 7; ++i)
            for (int j = 0; j < 32; ++j) {
                const double ph = 2 * M_PI * icos7[i] * j / 32.0;
                a[i][j] = cf(float(std::cos(ph)), float(std::sin(ph)));
            }
        return a;
    }();
    return c;
}

float sync8d(const cf* cd0, int i0, const cf* twk)
{
    float sync = 0;
    for (int i = 0; i < 7; ++i) {
        std::array<cf, 32> c = csync()[i];
        if (twk)
            for (int j = 0; j < 32; ++j) c[j] *= twk[j];
        for (int a = 0; a < 3; ++a) {
            const int i1 = i0 + i * 32 + a * 36 * 32;
            if (i1 < 0 || i1 + 31 > NP2 - 1) continue;
            cf z(0, 0);
            for (int j = 0; j < 32; ++j) z += cd0[i1 + j] * std::conj(c[j]);
            sync += std::norm(z);
        }
    }
    return sync;
}

// ---- tones, a priori information ----------------------------------------------------------------------------------

std::array<int, NN> tonesOf(const uint8_t* bits77)
{
    const Bits174 cw = encode(bits77);
    std::array<int, NN> t{};
    for (int i = 0; i < 7; ++i) t[i] = t[36 + i] = t[72 + i] = icos7[i];
    int k = 7;
    for (int j = 0; j < 58; ++j) {
        if (j == 29) k += 7;
        t[k++] = gray[cw[3 * j] * 4 + cw[3 * j + 1] * 2 + cw[3 * j + 2]];
    }
    return t;
}

struct ApInfo {
    bool haveMy = false, haveDx = false;
    std::array<int8_t, 58> sym{};   // +-1: my call (1..29) and DX call (30..58) as "MYCALL DXCALL RRR" packs them
};

ApInfo apset(const Station& st)
{
    ApInfo a;
    if (st.myCall.size() < 3) return a;
    const bool noDx = st.hisCall.size() < 3;
    const std::string msg = st.myCall + " " + (noDx ? std::string("KA1ABC") : st.hisCall) + " RRR";
    auto r = AetherSDR::ft8Pack77(msg);
    auto r2 = AetherSDR::ft8Pack77("<" + st.myCall + "> " + (noDx ? std::string("KA1ABC") : st.hisCall) + " RRR");
    if (!(r.ok && r.i3 == 1 && r.echo == msg)) {
        if (r2.ok && r2.i3 == 1) r = r2;   // a nonstandard call of mine travels as its hash
        else return a;
    }
    for (int i = 0; i < 58; ++i) a.sym[i] = int8_t(2 * r.bits[i] - 1);
    a.haveMy = true;
    a.haveDx = !noDx;
    return a;
}

constexpr int8_t kCq[29] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0};
constexpr int8_t kRrr[19] = {0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1};
constexpr int8_t k73[19] = {0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1};
constexpr int8_t kRr73[19] = {0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 0, 0, 1};       // grid "RR73" (WSJT-X 3.0)
constexpr int8_t kRr73Ack[19] = {0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1};    // acknowledgement (3.3)
constexpr int kApPasses[6] = {2, 2, 2, 4, 4, 3};
constexpr int kApTypes[6][4] = {{1, 2, 0, 0}, {2, 3, 0, 0}, {2, 3, 0, 0}, {3, 4, 5, 6}, {3, 4, 5, 6}, {3, 1, 2, 0}};

// ---- the signal's exact start and frequency, for a clean subtraction -------------------------------------------------
// Beyond WSJT-X: jt9 subtracts at the start of its 5 ms grid and the frequency of its 0.5 Hz grid; what that leaves of a
// strong signal hides its neighbors. Here both are fitted on the 200 Hz baseband: power of the correlation with the
// known waveform in 1 s blocks (so that fading does not matter), fractional delays by a phase ramp in frequency.

void fitSignal(const cf* cd0, const std::array<int, NN>& tone, int ibest, double f1, double& tstart, double& f0)
{
    constexpr int NF = 4096, BL = 200;
    const std::vector<cf> full = gfsk(tone.data(), NN, NSPS, 2.0, 0.0, false);   // made at 12 kHz: exact phase
    std::vector<cf> r(full.size() / 60);
    for (size_t i = 0; i < r.size(); ++i) r[i] = full[i * 60];
    std::vector<cf> R(NF, cf(0, 0));
    std::copy(r.begin(), r.end(), R.begin());
    fftc(R.data(), NF, true);
    std::vector<cf> rs(NF);
    auto score = [&](double tau, double df) {
        for (int k = 0; k < NF; ++k) {
            const int kk = k < NF / 2 ? k : k - NF;
            const double ph = -2 * M_PI * kk * tau / NF;
            rs[k] = R[k] * cf(float(std::cos(ph)), float(std::sin(ph)));
        }
        fftc(rs.data(), NF, false);
        double s = 0;
        cf z(0, 0);
        const double w = -2 * M_PI * df / 200;
        const cf step(float(std::cos(w)), float(std::sin(w)));
        cf rot(1, 0);
        for (int t = 0; t < NFFT2; ++t) {
            z += cd0[t] * std::conj(rs[t]) * rot;
            rot *= step;
            if ((t + 1) % BL == 0) { s += std::norm(z); z = cf(0, 0); }
            if ((t & 255) == 255) rot /= std::abs(rot);
        }
        return s + std::norm(z);
    };
    double tau = ibest, df = 0;
    auto line = [&](double& v, double step, int n, bool isTau) {
        double bestv = v, bests = -1;
        for (int i = -n; i <= n; ++i) {
            const double x = v + i * step;
            const double sc = isTau ? score(x, df) : score(tau, x);
            if (sc > bests) { bests = sc; bestv = x; }
        }
        const double a = isTau ? score(bestv - step, df) : score(tau, bestv - step);
        const double c = isTau ? score(bestv + step, df) : score(tau, bestv + step);
        const double den = a - 2 * bests + c;
        v = bestv + (den < 0 ? std::clamp(0.5 * step * (a - c) / den, -step, step) : 0.0);
    };
    line(tau, 0.25, 6, true);
    line(df, 0.1, 6, false);
    line(tau, 0.05, 3, true);
    line(df, 0.02, 3, false);
    tstart = tau / 200.0;
    f0 = std::lround(f1 / (12000.0 / NBIG)) * (12000.0 / NBIG) + df;
}

// ---- one candidate (ft8b.f90) -------------------------------------------------------------------------------------

struct Ctx {
    const Ft8Options* opt;
    const Station* st;
    ApInfo ap;
};

struct Try {
    bool ok = false;
    double tstart = 0, f0 = 0;   // fitted start (s from the slot's start) and frequency of the first tone
    std::array<uint8_t, 77> bits{};
    std::array<int, NN> tone{};
    double f1 = 0;
    int ibest = 0, nsync = 0, ap = 0, hard = 0, pass = 0;
    float dmin = 0;
};

void normalize(std::array<float, 174>& b)
{
    double s = 0, s2 = 0;
    for (float v : b) { s += v; s2 += double(v) * v; }
    const double av = s / 174, var = s2 / 174 - av * av;
    const float sig = float(var > 0 ? std::sqrt(var) : std::sqrt(s2 / 174));
    if (sig > 0)
        for (float& v : b) v /= sig;
}

bool acceptable(const uint8_t* bits)
{
    int n3 = bits[71] * 4 + bits[72] * 2 + bits[73], i3 = bits[74] * 4 + bits[75] * 2 + bits[76];
    if (i3 > 5 || (i3 == 0 && n3 > 6) || (i3 == 0 && n3 == 2)) return false;
    thread_local AetherSDR::Ft8HashBook scratch;
    bool ok = false;
    const std::string m = AetherSDR::ft8Unpack77(scratch, std::vector<int>(bits, bits + 77), ok);
    if (!ok || m.find("/R") != std::string::npos || m.compare(0, 4, "TU; ") == 0)
        if (i3 >= 1 && i3 <= 3) return false;   // ncontest 0
    return ok;
}

struct Front {
    std::vector<cf> cd0;
    double f1 = 0;
    int ibest = 0, nsync = 0;
    std::array<std::array<cf, 8>, NN> cs;
};

// Down-converts at the candidate's frequency, finds its start and frequency on the sync arrays, cuts the symbols.
Front frontEnd(const Big& big, double hz, double dt)
{
    Front F;
    F.cd0.resize(NFFT2);
    std::vector<cf>& cd0 = F.cd0;
    double f1 = hz;
    downsample(big, f1, cd0.data());
    const int i0 = nint((dt + 0.5) * 200);
    float smax = 0;
    int ibest = 0;
    for (int idt = i0 - 10; idt <= i0 + 10; ++idt) {
        const float s = sync8d(cd0.data(), idt, nullptr);
        if (s > smax) { smax = s; ibest = idt; }
    }
    smax = 0;
    double delfbest = 0;
    std::array<cf, 32> tw;
    for (int ifr = -5; ifr <= 5; ++ifr) {
        const double delf = ifr * 0.5;
        for (int j = 0; j < 32; ++j) {
            const double ph = 2 * M_PI * delf * j / 200.0;
            tw[j] = cf(float(std::cos(ph)), float(std::sin(ph)));
        }
        const float s = sync8d(cd0.data(), ibest, tw.data());
        if (s > smax) { smax = s; delfbest = delf; }
    }
    f1 += delfbest;
    downsample(big, f1, cd0.data());
    float ss[9];
    for (int k = 0; k < 9; ++k) ss[k] = sync8d(cd0.data(), ibest + k - 4, nullptr);
    ibest += int(std::max_element(ss, ss + 9) - ss) - 4;
    std::array<cf, 32> sym;
    int nsync = 0;
    for (int k = 0; k < NN; ++k) {
        const int i1 = ibest + k * 32;
        if (i1 >= 0 && i1 + 31 <= NP2 - 1) std::copy(cd0.begin() + i1, cd0.begin() + i1 + 32, sym.begin());
        else sym.fill(cf(0, 0));
        fftc(sym.data(), 32, true);
        for (int t = 0; t < 8; ++t) F.cs[k][t] = sym[t] / 1000.f;
    }
    for (int k = 0; k < 7; ++k)
        for (int a = 0; a < 3; ++a) {
            const auto& v = F.cs[k + 36 * a];
            int best = 0;
            for (int t = 1; t < 8; ++t)
                if (std::abs(v[t]) > std::abs(v[best])) best = t;
            if (best == icos7[k]) ++nsync;
        }
    F.f1 = f1;
    F.ibest = ibest;
    F.nsync = nsync;
    return F;
}

struct Metrics {
    std::array<float, 174> a{}, b{}, c{}, d{}, e{};   // LLRs: 1, 2 and 3 symbols at a time, 1 normalized, best of 1-3
};

Metrics metrics(const Front& F, int imetric)
{
    const auto& cs = F.cs;
    Metrics M;
    auto& ma = M.a; auto& mb = M.b; auto& mc = M.c; auto& md = M.d; auto& me = M.e;
    std::array<float, 512> s2;
    for (int nsym = 1; nsym <= 3; ++nsym) {
        const int nt = 1 << (3 * nsym), ibmax = nsym == 1 ? 2 : nsym == 2 ? 5 : 8;
        for (int ihalf = 1; ihalf <= 2; ++ihalf)
            for (int k = 1; k <= 29; k += nsym) {
                const int ks = (ihalf == 1 ? k + 7 : k + 43) - 1;
                for (int i = 0; i < nt; ++i) {
                    const int i1 = i / 64, i2 = (i & 63) / 8, i3 = i & 7;
                    float v;
                    if (nsym == 1) v = std::abs(cs[ks][gray[i3]]);
                    else if (nsym == 2) v = std::abs(cs[ks][gray[i2]] + cs[ks + 1][gray[i3]]);
                    else v = std::abs(cs[ks][gray[i1]] + cs[ks + 1][gray[i2]] + cs[ks + 2][gray[i3]]);
                    s2[i] = imetric == 2 ? v * v : v;
                }
                const int i32 = (k - 1) * 3 + (ihalf - 1) * 87;   // zero based
                for (int ib = 0; ib <= ibmax; ++ib) {
                    const int bit = ibmax - ib;
                    float m1 = -1e30f, m0 = -1e30f;
                    for (int i = 0; i < nt; ++i) {
                        if ((i >> bit) & 1) m1 = std::max(m1, s2[i]);
                        else m0 = std::max(m0, s2[i]);
                    }
                    const float bm = m1 - m0;
                    if (i32 + ib > 173) continue;
                    if (nsym == 1) {
                        ma[i32 + ib] = bm;
                        const float den = std::max(m1, m0);
                        md[i32 + ib] = den > 0 ? bm / den : 0.f;
                    } else if (nsym == 2) {
                        mb[i32 + ib] = bm;
                    } else {
                        mc[i32 + ib] = bm;
                    }
                }
            }
    }
    for (int i = 0; i < 174; ++i) {
        float v = ma[i];
        if (std::fabs(mb[i]) > std::fabs(v)) v = mb[i];
        if (std::fabs(mc[i]) > std::fabs(v)) v = mc[i];
        me[i] = v;
    }
    for (auto* m : {&ma, &mb, &mc, &md, &me}) {
        normalize(*m);
        for (float& v : *m) v *= 2.83f;
    }
    return M;
}

Try ft8b(const Big& big, const Cand& cand, int imetric, const Ctx& ctx)
{
    Try r;
    const Ft8Options& opt = *ctx.opt;
    const Front F = frontEnd(big, cand.hz, cand.dt);
    const double f1 = F.f1;
    const int ibest = F.ibest, nsync = F.nsync;
    int syncmin = imetric == 2 ? 7 : 6;
    if (opt.depth <= 2) syncmin = 8;
    if (nsync <= syncmin) return r;
    const Metrics M = metrics(F, imetric);
    const auto &ma = M.a, &mb = M.b, &mc = M.c, &md = M.d, &me = M.e;
    const Station& st = *ctx.st;
    const int prog = std::clamp(st.progress, 0, 5);
    int npasses = 5;
    if (opt.ap) npasses = opt.apCqOnly ? 7 : 5 + 2 * kApPasses[prog];
    struct Pass {
        const std::array<float, 174>* llr;
        int type;
        bool ack;
    };
    std::vector<Pass> passes = {{&ma, 0, false}, {&mb, 0, false}, {&mc, 0, false}, {&md, 0, false}, {&me, 0, false}};
    for (int ip = 6; ip <= npasses; ++ip) {
        const int type = opt.apCqOnly ? 1 : kApTypes[prog][(ip - 4) / 2 - 1];
        passes.push_back({(ip - 5) % 2 == 1 ? &ma : &mc, type, false});
        if (type == 6 && opt.bothRr73) passes.push_back({(ip - 5) % 2 == 1 ? &ma : &mc, type, true});
    }
    const int napwid = opt.apWidthHz;
    int passNo = 0;
    for (const Pass& p : passes) {
        ++passNo;
        Llr llr;
        std::copy(p.llr->begin(), p.llr->end(), llr.begin());
        std::array<uint8_t, 174> apmask{};
        if (p.type > 0) {
            const int t = p.type;
            if (t >= 3 && std::fabs(f1 - st.rxHz) > napwid && std::fabs(f1 - st.txHz) > napwid) continue;
            if (t >= 2 && !ctx.ap.haveMy) continue;
            if (t >= 3 && !ctx.ap.haveDx) continue;
            float apmag = 0;
            for (float v : llr) apmag = std::max(apmag, std::fabs(v));
            apmag *= 1.1f;
            auto set = [&](int i, int s) { apmask[i] = 1; llr[i] = apmag * s; };
            if (t == 1)
                for (int i = 0; i < 29; ++i) set(i, 2 * kCq[i] - 1);
            if (t == 2)
                for (int i = 0; i < 29; ++i) set(i, ctx.ap.sym[i]);
            if (t == 3)
                for (int i = 0; i < 58; ++i) set(i, ctx.ap.sym[i]);
            if (t <= 3) {
                set(74, -1); set(75, -1); set(76, 1);
            } else {
                for (int i = 0; i < 58; ++i) set(i, ctx.ap.sym[i]);
                const int8_t* tail = t == 4 ? kRrr : t == 5 ? k73 : p.ack ? kRr73Ack : kRr73;
                for (int i = 0; i < 19; ++i) set(58 + i, 2 * tail[i] - 1);
            }
        }
        DecodeOptions dopt;
        dopt.maxOsd = opt.depth == 1 ? -1 : 2;
        dopt.osdDepth = 2;
        const DecodeResult d = decode174(llr, apmask.data(), dopt);
        if (!d.ok || d.hardErrors < 0 || d.hardErrors > 36) continue;
        bool any = false;
        for (int i = 0; i < 174; ++i) any |= d.cw[i];
        if (!any) continue;
        if (!acceptable(d.cw.data())) continue;
        r.ok = true;
        std::copy(d.cw.begin(), d.cw.begin() + 77, r.bits.begin());
        r.tone = tonesOf(r.bits.data());
        fitSignal(F.cd0.data(), r.tone, ibest, f1, r.tstart, r.f0);
        r.f1 = f1;
        r.ibest = ibest;
        r.nsync = nsync;
        r.ap = p.type;
        r.hard = d.hardErrors;
        r.dmin = d.dmin;
        r.pass = passNo;
        return r;
    }
    return r;
}

// ---- subtraction (subtractft8.f90) ----------------------------------------------------------------------------------

struct SubFilter {
    static constexpr int NF = NMAX;
    int nfilt;
    std::vector<cf> w;
    std::vector<float> endc;
    explicit SubFilter(int n) : nfilt(n), w(NF, cf(0, 0)), endc(n / 2 + 1)
    {
        std::vector<double> win(nfilt + 1);
        double sum = 0;
        for (int j = -nfilt / 2; j <= nfilt / 2; ++j) {
            win[j + nfilt / 2] = std::pow(std::cos(M_PI * j / nfilt), 2);
            sum += win[j + nfilt / 2];
        }
        for (int j = -nfilt / 2; j <= nfilt / 2; ++j) w[(j + NF) % NF] = cf(float(win[j + nfilt / 2] / sum), 0);
        fftc(w.data(), NF, true);
        for (auto& v : w) v /= float(NF);
        for (int i = 0; i <= nfilt / 2; ++i) {
            double s = 0;
            for (int m = i; m <= nfilt / 2; ++m) s += win[m + nfilt / 2];
            endc[i] = float(1.0 / (1.0 - s / sum));
        }
    }
};

const SubFilter& subFilter(int nfilt)
{
    static const SubFilter f4000(4000), f2000(2000), f1000(1000);
    return nfilt <= 1000 ? f1000 : nfilt <= 2000 ? f2000 : f4000;
}

// One subtracted signal: what was taken out of the audio, so that it can be put back and fitted again.
struct Model {
    int nstart = 0;
    std::vector<float> y;   // NFRAME samples from nstart
};

// Subtracts the signal of these tones starting at sample nstart: its slowly varying complex amplitude is the audio
// times the conjugate reference, smoothed over nfilt samples (jt9: 4000). Returns its power (input units).
double subtract(float* dd, const std::array<int, NN>& tone, double f0, int nstart, int nfilt = 4000, Model* model = nullptr)
{
    const SubFilter& f = subFilter(nfilt);
    const std::vector<cf> ref = gfsk(tone.data(), NN, NSPS, 2.0, f0, false);
    std::vector<cf> c(NMAX, cf(0, 0));
    for (int i = 0; i < NFRAME; ++i) {
        const int j = nstart + i;
        if (j >= 0 && j < NMAX) c[i] = dd[j] * std::conj(ref[i]);
    }
    fftc(c.data(), NMAX, true);
    for (int i = 0; i < NMAX; ++i) c[i] *= f.w[i];
    fftc(c.data(), NMAX, false);
    for (int i = 0; i <= f.nfilt / 2; ++i) {
        c[i] *= f.endc[i];
        c[NFRAME - 1 - i] *= f.endc[i];
    }
    if (model) {
        model->nstart = nstart;
        model->y.assign(NFRAME, 0.f);
    }
    double p = 0;
    int n = 0;
    for (int i = 0; i < NFRAME; ++i) {
        const int j = nstart + i;
        if (j < 0 || j >= NMAX) continue;
        const float y = 2.f * (c[i] * ref[i]).real();
        dd[j] -= y;
        if (model) model->y[i] = y;
        p += std::norm(c[i]);
        ++n;
    }
    return n ? 2 * p / n : 0;
}

void putBack(float* dd, const Model& m)
{
    for (int i = 0; i < int(m.y.size()); ++i) {
        const int j = m.nstart + i;
        if (j >= 0 && j < NMAX) dd[j] += m.y[i];
    }
}

template <class F>
void parallel(int n, int threads, F&& fn)
{
    if (threads <= 1 || n < 2) {
        for (int i = 0; i < n; ++i) fn(i);
        return;
    }
    std::atomic<int> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::min(threads, n); ++t)
        pool.emplace_back([&] {
            for (int i; (i = next++) < n;) fn(i);
        });
    for (auto& t : pool) t.join();
}

// ---- plausibility of weak decodes ------------------------------------------------------------------------------------
// Beyond WSJT-X 3.0.2. On noise almost every false decode is a message nobody sends at that level: a rare message type,
// "R" with a grid, a callsign no country issues. Only weak decodes are held to this; strong ones always pass.

bool isGrid4(const std::string& g);
std::vector<std::string> words(const std::string& m);

bool plausibleWeak(const std::string& m, const uint8_t* bits, const Ft8Options& opt)
{
    const int n3 = bits[71] * 4 + bits[72] * 2 + bits[73], i3 = bits[74] * 4 + bits[75] * 2 + bits[76];
    if (!opt.contest && (i3 == 3 || i3 == 5 || (i3 == 0 && (n3 == 3 || n3 == 4)))) return false;   // contest exchanges
    if (!opt.hound && i3 == 0 && n3 == 1) return false;                                            // Fox's multi-answers
    if (i3 == 0 && (n3 == 5 || n3 == 6)) return false;                                             // telemetry, WSPR
    const auto w = words(m);
    if (w.size() == 4 && w[2] == "R" && isGrid4(w[3])) return false;
    for (const auto& c : w) {
        if (c == "<...>" && i3 == 4) return false;
        if (c.size() >= 3 && (c[0] == '0' || c[0] == '1') && std::isalpha((unsigned char)c[1])) return false;
    }
    return true;
}

// ---- a7: the next message of a station heard in the same sequence 30 s ago (ft8_a7.f90) ------------------------------

std::vector<std::string> words(const std::string& m)
{
    std::vector<std::string> w;
    size_t i = 0;
    while (i < m.size()) {
        while (i < m.size() && m[i] == ' ') ++i;
        size_t j = i;
        while (j < m.size() && m[j] != ' ') ++j;
        if (j > i) w.push_back(m.substr(i, j - i));
        i = j;
    }
    return w;
}

bool isGrid4(const std::string& g)
{
    return g.size() == 4 && g[0] >= 'A' && g[0] <= 'R' && g[1] >= 'A' && g[1] <= 'R' && std::isdigit((unsigned char)g[2]) &&
           std::isdigit((unsigned char)g[3]);
}

struct A7Entry {
    float dt = 0, hz = 0;
    std::string c1, c2, grid;   // c1 may be "CQ" or "CQ DX"
    bool used = false;          // the same station was decoded near here this period
};

// ft8_a7_save's table entry for a decode, or false when it has none.
bool a7Entry(const std::string& msg, float dt, float hz, A7Entry& e)
{
    if (msg.find('/') != std::string::npos || msg.find('<') != std::string::npos) return false;
    const auto w = words(msg);
    if (w.size() < 2 || w[0].compare(0, 3, "CQ_") == 0) return false;
    e = A7Entry{};
    e.dt = dt;
    e.hz = hz;
    if (w[0] == "CQ" && w[1].size() <= 2) {
        if (w.size() < 3) return false;
        e.c1 = "CQ " + w[1];
        e.c2 = w[2];
    } else {
        e.c1 = w[0];
        e.c2 = w[1];
    }
    if (isGrid4(w.back()) && w.back() != "RR73") e.grid = w.back();
    return true;
}

struct Hyp {
    std::string text;
    Bits174 cw;
};

std::vector<Hyp> a7Hypotheses(const A7Entry& e, bool bothRr73)
{
    std::vector<Hyp> h;
    const bool cq = e.c1.compare(0, 2, "CQ") == 0;
    const std::string c1 = cq ? std::string("QU1RK") : e.c1;   // decoys, as in jt9: they compete, never win
    auto add = [&](const std::string& t, bool ack) {
        const auto r = AetherSDR::ft8Pack77(t);
        if (!r.ok || r.undefined) return;
        std::array<uint8_t, 77> b{};
        for (int i = 0; i < 77; ++i) b[i] = uint8_t(r.bits[i]);
        if (ack) {   // WSJT-X 3.3's RR73: igrid4 = 32403 instead of the grid RR73
            if (r.i3 != 1) return;
            for (int i = 0; i < 15; ++i) b[59 + i] = (32403 >> (14 - i)) & 1;
        }
        h.push_back({t, encode(b.data())});
    };
    const std::string base = c1 + " " + e.c2;
    add(base, false);
    add(base + " RRR", false);
    add(base + " RR73", false);
    if (bothRr73) add(base + " RR73", true);
    add(base + " 73", false);
    add(e.grid.empty() ? "CQ " + e.c2 : "CQ " + e.c2 + " " + e.grid, false);
    if (!e.grid.empty()) add(base + " " + e.grid, false);
    char rpt[8];
    for (int s = -50; s <= 49; ++s) {
        std::snprintf(rpt, sizeof rpt, "%+03d", s);
        add(base + " " + rpt, false);
        add(base + " R" + rpt, false);
    }
    return h;
}

struct A7Try {
    bool ok = false;
    std::string text;
    std::array<int, NN> tone{};
    double tstart = 0, f0 = 0;
    int hard = 0;
    float dmin = 0;
};

A7Try a7Decode(const Big& big, const A7Entry& e, const Ft8Options& opt)
{
    A7Try r;
    const Front F = frontEnd(big, e.hz, e.dt);
    const Metrics M = metrics(F, 1);
    const auto hyps = a7Hypotheses(e, opt.bothRr73);
    if (hyps.size() < 2) return r;
    const std::array<float, 174>* sets[4] = {&M.a, &M.b, &M.c, &M.d};
    float best = 1e30f, second = 1e30f;
    const Hyp* bh = nullptr;
    int bhard = 0;
    for (const Hyp& h : hyps) {
        float dm = 1e30f;
        int hard = 0;
        for (auto* m : sets) {
            float dsum = 0;
            int n = 0;
            for (int i = 0; i < 174; ++i)
                if (((*m)[i] >= 0) != (h.cw[i] == 1)) { dsum += std::fabs((*m)[i]); ++n; }
            if (dsum < dm) { dm = dsum; hard = n; }
        }
        if (dm < best) { second = best; best = dm; bh = &h; bhard = hard; }
        else if (dm < second) second = dm;
    }
    if (!bh || best > 100.f || second / std::max(best, 1e-6f) < 1.3f) return r;
    if (bh->text.compare(0, 6, "QU1RK ") == 0) return r;
    if (bh->text.compare(0, 3, "CQ ") == 0 && e.grid.empty()) return r;
    r.ok = true;
    r.text = bh->text;
    std::array<uint8_t, 77> b{};
    std::copy(bh->cw.begin(), bh->cw.begin() + 77, b.begin());
    r.tone = tonesOf(b.data());
    r.hard = bhard;
    r.dmin = best;
    fitSignal(F.cd0.data(), r.tone, F.ibest, F.f1, r.tstart, r.f0);
    return r;
}

}  // namespace

struct Ft8Decoder::Impl {
    AetherSDR::Ft8HashBook book;
    std::vector<A7Entry> a7[2];   // per sequence: the stations decoded in it, and in which slot
    long a7Slot[2] = {-100, -100};
};

Ft8Decoder::Ft8Decoder() : d(new Impl) {}
Ft8Decoder::~Ft8Decoder() = default;

std::vector<Ft8Decode> Ft8Decoder::decode(const float* audio, long slot, const Ft8Options& opt, const Station& st)
{
    std::vector<float> dd(audio, audio + NMAX);
    const int seq = int(((slot % 2) + 2) % 2);
    std::vector<A7Entry> prev = d->a7Slot[seq] == slot - 2 ? d->a7[seq] : std::vector<A7Entry>{};
    std::vector<A7Entry> now;
    auto remember = [&](const std::string& m, float dt, float hz) {
        A7Entry e;
        if (!a7Entry(m, dt, hz, e)) return;
        for (auto& p : prev)
            if (std::fabs(p.hz - hz) <= 3.f && p.c2 == e.c2) p.used = true;
        now.push_back(e);
    };
    Ctx ctx{&opt, &st, apset(st)};
    const int threads = opt.threads > 0 ? opt.threads : std::max(1u, std::thread::hardware_concurrency());
    std::vector<Ft8Decode> out;
    struct Sig {
        std::array<int, NN> tone;
        double f0;
        int nstart;
        double snr;
        Model model;
    };
    std::vector<Sig> sigs;   // everything subtracted, duplicates included
    const float syncmin = opt.depth <= 2 ? 2.1f : 1.3f;
    auto take = [&](const std::array<int, NN>& tone, double f0, double tstart, const Spectrum& sp) {
        Sig g{tone, f0, nint(tstart * 12000), 0, {}};
        const double p = subtract(dd.data(), tone, f0, g.nstart, 4000, opt.refine ? &g.model : nullptr);
        const int bin = std::clamp(nint((f0 + 22) / kDf) - 1, 0, NH1 - 1);
        g.snr = 10 * std::log10(std::max(p, 1e-12) / (sp.noise[bin] * 2500.0 / 6000.0));
        sigs.push_back(std::move(g));
        return sigs.back().snr;
    };
    auto known = [&](const std::string& m) {
        return std::any_of(out.begin(), out.end(), [&](const Ft8Decode& x) { return x.message == m; });
    };
    // One pass: candidates on the audio as it now is, decoded in parallel, then subtracted in order (as jt9).
    auto pass = [&](int imetric, int passNo) {
        const Spectrum sp = spectrum(dd.data());
        const std::vector<Cand> cands = candidates(sp, opt.lowHz, opt.highHz, syncmin, st.rxHz, 1000);
        const Big big(dd.data());
        std::vector<Try> tries(cands.size());
        parallel(int(cands.size()), threads, [&](int i) { tries[i] = ft8b(big, cands[i], imetric, ctx); });
        int fresh = 0;
        for (const Try& t : tries) {
            if (!t.ok) continue;
            const double snr = take(t.tone, t.f0, t.tstart, sp);
            if (t.nsync <= 10 && snr < -25) continue;
            bool ok = false;
            const std::string m = AetherSDR::ft8Unpack77(d->book, std::vector<int>(t.bits.begin(), t.bits.end()), ok);
            if (!ok || known(m)) continue;
            if (opt.weakCheck && snr < opt.weakBelow && !plausibleWeak(m, t.bits.data(), opt)) continue;
            Ft8Decode r;
            r.message = m;
            r.snr = std::max(-25, nint(snr));
            r.dt = float(t.tstart - 0.5);
            r.hz = float(t.f0);
            r.ap = t.ap;
            r.hardErrors = t.hard;
            r.dmin = t.dmin;
            r.pass = passNo;
            out.push_back(r);
            remember(m, r.dt, r.hz);
            ++fresh;
        }
        return fresh;
    };
    auto a7 = [&]() {
        if (!opt.ap || !opt.a7 || prev.empty()) return 0;
        const Spectrum sp = spectrum(dd.data());
        const Big big(dd.data());
        std::vector<A7Try> tries(prev.size());
        parallel(int(prev.size()), threads, [&](int i) {
            if (!prev[i].used) tries[i] = a7Decode(big, prev[i], opt);
        });
        int fresh = 0;
        for (size_t i = 0; i < tries.size(); ++i) {
            const A7Try& t = tries[i];
            if (!t.ok || known(t.text)) continue;
            const double snr = take(t.tone, t.f0, t.tstart, sp);
            prev[i].used = true;
            Ft8Decode r;
            r.message = t.text;
            r.snr = std::max(-25, nint(snr));
            r.dt = float(t.tstart - 0.5);
            r.hz = float(t.f0);
            r.ap = 7;
            r.hardErrors = t.hard;
            r.dmin = t.dmin;
            r.pass = 70;
            out.push_back(r);
            remember(r.message, r.dt, r.hz);
            ++fresh;
        }
        return fresh;
    };
    // Each signal again, strongest first, against what its neighbors left: its amplitude is now measured without them.
    auto refine = [&]() {
        std::vector<int> order(sigs.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return sigs[x].snr > sigs[y].snr; });
        for (int i : order) {
            Sig& g = sigs[i];
            putBack(dd.data(), g.model);
            subtract(dd.data(), g.tone, g.f0, g.nstart, g.snr > opt.fastAbove ? opt.fastFilter : 4000, &g.model);
        }
    };

    const int npass = opt.depth == 1 ? 2 : 3;
    for (int ipass = 1; ipass <= npass; ++ipass) {
        if (ipass == 3 && out.empty()) continue;
        pass(ipass == 1 ? 1 : 2, ipass);
    }
    a7();
    for (int k = 0; opt.refine && k < opt.extraPasses; ++k) {
        refine();
        const int n = pass(2, 4 + k) + a7();
        if (n == 0) break;
    }
    d->a7[seq] = now;
    d->a7Slot[seq] = slot;
    if (const char* f = std::getenv("FT8DEC_RESIDUE")) {   // for study: the audio after all subtractions
        if (FILE* fp = std::fopen(f, "wb")) { std::fwrite(dd.data(), sizeof(float), dd.size(), fp); std::fclose(fp); }
    }
    return out;
}

}  // namespace dec
