// FT8 receive; see ft8.h. Derived from WSJT-X (GPL-3.0); WSJT-X and its modes are Copyright (C) 2001-2026 by Joseph
// Taylor, K1JT, and other members of the WSJT Development Group.
#include "fastmath.h"
#include "ft8.h"
#include <chrono>

#include "Ft8Pack77.h"
#include "common.h"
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
constexpr int NP2 = 3000, NBIG = 192000, NFFT2 = 3200, NFRAME = NSPS * NN;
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

// samples: how much of the slot is audio (an early stage has only its start); the noise is measured on that part
Spectrum spectrum(const float* dd, int samples = NMAX, int threads = 1)
{
    const int rows = samples >= NMAX ? NHSYM : std::clamp((samples - NSPS) / NSTEP + 1, 10, NHSYM);
    Spectrum sp;
    sp.s.assign(size_t(NH1) * NHSYM, 0.f);
    // the rows, and below the bins, are independent: in parallel, the same result
    const int nt = std::max(1, std::min(threads, 8));
    parallel(nt, nt, [&](int t) {
        std::vector<float> x(NFFT1);
        std::vector<cf> cx(NFFT1 / 2 + 1);
        for (int j = 1 + t; j <= NHSYM; j += nt) {
            const int ia = (j - 1) * NSTEP;
            for (int i = 0; i < NSPS; ++i) x[i] = dd[ia + i] / 300.f;
            std::fill(x.begin() + NSPS, x.end(), 0.f);
            fftr(x.data(), NFFT1, cx.data());
            for (int i = 1; i <= NH1; ++i) sp.s[size_t(j - 1) * NH1 + (i - 1)] = std::norm(cx[i]);
        }
    });
    // Noise: the 10% point over time of each bin, as an exponential variable's mean; then the 30% point of those
    // within 300 Hz, so that a station, which fills its own 50 Hz, does not count as noise.
    std::vector<float> q(NH1);
    parallel(nt, nt, [&](int t) {
        std::vector<float> col(rows);
        for (int i = 1 + t; i <= NH1; i += nt) {
            for (int m = 1; m <= rows; ++m) col[m - 1] = sp.at(i, m);
            std::nth_element(col.begin(), col.begin() + rows / 10, col.end());
            q[i - 1] = col[rows / 10] / 0.10536f * 90000.f / NSPS;
        }
    });
    sp.noise.resize(NH1);
    parallel(nt, nt, [&](int t) {
        std::vector<float> w;
        for (int i = t; i < NH1; i += nt) {
            w.clear();
            for (int k = std::max(0, i - 96); k <= std::min(NH1 - 1, i + 96); ++k) w.push_back(q[k]);
            std::nth_element(w.begin(), w.begin() + w.size() * 3 / 10, w.end());
            sp.noise[i] = w[w.size() * 3 / 10];
        }
    });
    return sp;
}

std::vector<Cand> candidates(const Spectrum& sp, int nfa, int nfb, float syncmin, int nfqso, int maxcand, bool secondStart)
{
    const int ia = std::max(1, nint(nfa / kDf)), ib = std::min(nint(nfb / kDf), NH1 - 14);
    const int jstrt = int(0.5f / kTstep);
    const int iz = ib - ia + 1;
    if (iz < 1) return {};
    std::vector<float> red(NH1 + 1, 0.f), red2(NH1 + 1, 0.f);
    std::vector<int> jpeak(NH1 + 1, 0), jpeak2(NH1 + 1, 0), jpeak3(NH1 + 1, 0);
    std::vector<float> red3(NH1 + 1, 0.f);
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
        if (secondStart) {   // as WSJT-Z: the best start at least 0.2 s from those two: another station on this frequency
            int b3 = -JZ - 1;
            for (int j = -JZ; j <= JZ; ++j)
                if (std::abs(j - b1) > 4 && std::abs(j - b2) > 4 && !std::isnan(row[j + JZ]) && (b3 < -JZ || row[j + JZ] > row[b3 + JZ])) b3 = j;
            if (b3 >= -JZ) { jpeak3[i] = b3; red3[i] = row[b3 + JZ]; }
        }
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
        red3[i] /= base2;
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
    if (secondStart)
        for (int i = 1; i <= iz && int(c0.size()) < 1000; ++i) {
            const int n = ia + o2[iz - i];
            if (red3[n] >= std::max(syncmin, 1.3f)) c0.push_back({n * kDf, (jpeak3[n] - 0.5f) * kTstep, red3[n]});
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

// ---- carriers ------------------------------------------------------------------------------------------------------
// Beyond WSJT-X: a steady carrier (a birdie, someone tuning) over an FT8 signal ruins its symbols. FT8 holds a tone for
// 1.3 s at most (8 equal symbols in a CQ); a line that stays within 3 Hz for 2.5 s or more is taken out first, with the
// same slowly varying amplitude as a station.

int removeCarriers(float* dd, int nfa, int nfb)
{
    // In the slot's spectrum (1/16 Hz bins) a carrier of 2.5 s or more is a spike 0.4 Hz wide or less; even a strong FT8
    // station spreads each tone over 6 Hz. A spike 20 dB over the median of its +-4 Hz is a carrier.
    const Big big(dd);
    const double df = 12000.0 / NBIG;
    const int ia = nint(nfa / df), ib = std::min(nint((nfb + 60) / df), NBIG / 2 - 70);
    std::vector<float> p(NBIG / 2 + 1);
    for (int i = 0; i <= NBIG / 2; ++i) p[i] = std::norm(big.cx[i]);
    std::vector<float> w;
    int n = 0;
    for (int i = std::max(ia, 70); i <= ib; ++i) {
        if (p[i] < p[i - 1] || p[i] < p[i + 1]) continue;
        w.clear();
        for (int j = i - 64; j <= i + 64; ++j)
            if (std::abs(j - i) > 8) w.push_back(p[j]);
        std::nth_element(w.begin(), w.begin() + w.size() / 2, w.end());
        if (p[i] < 100.f * w[w.size() / 2]) continue;
        // narrow: half the power within +-0.25 Hz
        float near = 0, wide = 0;
        for (int j = -32; j <= 32; ++j) {
            wide += p[i + j];
            if (std::abs(j) <= 4) near += p[i + j];
        }
        if (near < 0.5f * wide) continue;
        const double ya = std::sqrt(p[i - 1]), yb = std::sqrt(p[i]), yc = std::sqrt(p[i + 1]);
        const double den = ya - 2 * yb + yc;
        const double f = (i + (den < 0 ? 0.5 * (ya - yc) / den : 0.0)) * df;
        std::vector<cf> ref(NMAX);
        for (int k = 0; k < NMAX; ++k) {
            const double ph = 2 * M_PI * f * k / 12000.0;
            ref[k] = cf(float(std::cos(ph)), float(std::sin(ph)));
        }
        lpfSubtract(dd, NMAX, ref, 0, 4000, nullptr, 0, NMAX);
        ++n;
        i += 8;
    }
    return n;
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

constexpr int kApDxAny = 34, kApDx73 = 35, kApDxRr73 = 36;   // ??? DX ???, ??? DX 73, ??? DX RR73 (35, 36: WSJT-X's numbers)
constexpr bool assumesCall(int ap) { return (ap >= 2 && ap <= 6) || ap >= kApDxAny; }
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
        {   // the delay as a phase ramp; the rotation by recurrence, renormalized now and then
            const double w = -2 * M_PI * tau / NF;
            const std::complex<double> st(std::cos(w), std::sin(w));
            std::complex<double> r(1, 0);
            for (int k = 0; k < NF / 2; ++k) {
                rs[k] = R[k] * cf(float(r.real()), float(r.imag()));
                r *= st;
                if ((k & 511) == 511) r /= std::abs(r);
            }
            r = std::complex<double>(std::cos(w * -NF / 2), std::sin(w * -NF / 2));
            for (int k = NF / 2; k < NF; ++k) {
                rs[k] = R[k] * cf(float(r.real()), float(r.imag()));
                r *= st;
                if ((k & 511) == 511) r /= std::abs(r);
            }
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

// The start and frequency offset (Hz) with the most power, each Costas array added coherently
double coherentSync(const cf* cd0, int& ibest)
{
    constexpr int LAG = 3, FR = 8, SUB = 4;   // each symbol in 4 parts of 40 ms: 1 Hz turns 14 degrees in one
    static const auto rot = [] {
        std::array<std::array<cf, 7 * SUB>, 2 * FR + 1> r{};
        for (int f = -FR; f <= FR; ++f)
            for (int i = 0; i < 7 * SUB; ++i) {
                const double ph = -2 * M_PI * (f * 0.125) * (i * (32 / SUB)) / 200.0;
                r[f + FR][i] = cf(float(std::cos(ph)), float(std::sin(ph)));
            }
        return r;
    }();
    float best = -1;
    int bl = 0, bf = 0;
    for (int lag = -LAG; lag <= LAG; ++lag) {
        std::array<std::array<cf, 7 * SUB>, 3> z{};
        for (int a = 0; a < 3; ++a)
            for (int i = 0; i < 7; ++i) {
                const int i1 = ibest + lag + (i + a * 36) * 32;
                if (i1 < 0 || i1 + 31 > NP2 - 1) continue;
                for (int j = 0; j < 32; ++j) z[a][i * SUB + j / (32 / SUB)] += cd0[i1 + j] * std::conj(csync()[i][j]);
            }
        for (int f = 0; f <= 2 * FR; ++f) {
            float p = 0;
            for (const auto& q : z) {
                cf t(0, 0);
                for (int i = 0; i < 7 * SUB; ++i) t += q[i] * rot[f][i];
                p += std::norm(t);
            }
            if (p > best) { best = p; bl = lag; bf = f - FR; }
        }
    }
    ibest += bl;
    return bf * 0.125;
}

struct Front {
    std::vector<cf> cd0;
    double f1 = 0;
    int ibest = 0, nsync = 0;
    std::array<std::array<cf, 8>, NN> cs;
};

// Down-converts at the candidate's frequency, finds its start and frequency on the sync arrays, cuts the symbols.
// fine: beyond WSJT-X, a last search with each sync array's 7 symbols added coherently: +-15 ms, +-1 Hz in 1/8 Hz steps.
// Symbol by symbol the frequency is only good to about 0.4 Hz on a weak signal, which costs the 3-symbol metrics most.
Front frontEnd(const Big& big, double hz, double dt, bool fine)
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
    if (fine) {
        const double d = coherentSync(cd0.data(), ibest);
        if (d != 0) {   // a multiple of 1/16 Hz, as f1 is: fitSignal's grid
            f1 += d;
            downsample(big, f1, cd0.data());
        }
    }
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
    std::array<float, 174> f{}, g{};                  // likelihoods with the signal's own level: 1 and 3 symbols at a time
    std::array<float, 174> h{}, i{};                  // the same, each symbol and tone weighted by its own noise
    std::array<std::array<float, 8>, NN> w{};         // that noise (weightedLikelihoods); 0 for a symbol without audio
};

double logI0Exact(double x)
{
    x = std::fabs(x);
    if (x < 3.75) {
        const double y = (x / 3.75) * (x / 3.75);
        return std::log(1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492 + y * (0.2659732 + y * (0.360768e-1 + y * 0.45813e-2))))));
    }
    const double y = 3.75 / x;
    return x - 0.5 * std::log(x) +
           std::log(0.39894228 + y * (0.1328592e-1 + y * (0.225319e-2 + y * (-0.157565e-2 + y * (0.916281e-2 + y * (-0.2057706e-1 +
                    y * (0.2635537e-1 + y * (-0.1647633e-1 + y * 0.392377e-2))))))));
}

// log I0(x) for x >= 0: x less a smooth part, from a table below 16 and its asymptote above.
inline double logI0(double x)
{
    static const SmallTable less([](double v) { return v - logI0Exact(v); }, 0.f);
    return x < 16 ? x - less(float(x)) : x - 0.5 * std::log(2 * M_PI * x) + 1 / (8 * x);
}

// Beyond WSJT-X: noncoherent likelihoods. Each tone hypothesis scores log I0(2 A |r| / s2), with s2 the noise power per tone
// and A the signal's amplitude near this symbol (a running median of the strongest tones), so that a fade lowers the
// confidence of the symbols in it instead of all of them. Bit LLRs by log-sum-exp over the hypotheses.
void likelihoods(const Front& F, Metrics& M)
{
    const auto& cs = F.cs;
    std::vector<float> others, mx(NN);
    for (int k = 0; k < NN; ++k) {
        std::array<float, 8> p;
        for (int t = 0; t < 8; ++t) p[t] = std::norm(cs[k][t]);
        std::sort(p.begin(), p.end());
        mx[k] = std::sqrt(p[7]);
        for (int t = 0; t < 7; ++t) others.push_back(p[t]);
    }
    std::nth_element(others.begin(), others.begin() + others.size() / 2, others.end());
    const double s2 = std::max(1e-20, double(others[others.size() / 2]) / std::log(2.0) * 1.15);
    std::vector<double> A(NN);
    for (int k = 0; k < NN; ++k) {
        std::vector<float> w;
        for (int j = std::max(0, k - 4); j <= std::min(NN - 1, k + 4); ++j) w.push_back(mx[j]);
        std::nth_element(w.begin(), w.begin() + w.size() / 2, w.end());
        const double a2 = double(w[w.size() / 2]) * w[w.size() / 2] - s2;
        A[k] = std::sqrt(std::max(a2, 0.05 * s2));
    }
    auto lse = [](double a, double b) { return logAddExp(a, b); };
    for (int nsym : {1, 3}) {
        auto& out = nsym == 1 ? M.f : M.g;
        const int nt = 1 << (3 * nsym), nb = 3 * nsym;
        std::vector<double> L(nt);
        for (int ihalf = 0; ihalf < 2; ++ihalf)
            for (int k = 0; k < 29; k += nsym) {
                const int ks = (ihalf == 0 ? k + 7 : k + 43);
                double amp = 0;
                for (int j = 0; j < nsym; ++j) amp += A[std::min(ks + j, NN - 1)];
                amp /= nsym;
                for (int i = 0; i < nt; ++i) {
                    cf z(0, 0);
                    for (int j = 0; j < nsym; ++j) {
                        const int sh = 3 * (nsym - 1 - j);
                        z += cs[std::min(ks + j, NN - 1)][gray[(i >> sh) & 7]];
                    }
                    L[i] = logI0(2 * amp * mag(z) / s2);
                }
                for (int ib = 0; ib < nb; ++ib) {
                    const int pos = 3 * k + ihalf * 87 + ib;
                    if (pos >= 174 || (ihalf == 0 && pos >= 87)) continue;
                    const int bit = nb - 1 - ib;
                    double l1 = -1e300, l0 = -1e300;
                    for (int i = 0; i < nt; ++i) {
                        if ((i >> bit) & 1) l1 = lse(l1, L[i]);
                        else l0 = lse(l0, L[i]);
                    }
                    out[pos] = float(std::clamp(l1 - l0, -25.0, 25.0));
                }
            }
    }
}

// Beyond WSJT-X: likelihoods for a signal among others. What is left of its neighbors is noise that differs from symbol to
// symbol and from tone to tone: W = (level of the symbol's weak tones, median of 3 symbols) x (the tone's level over the
// slot). Each hypothesis scores log I0(2 A |sum r / W|) - A^2 sum 1 / W, so a tone under a neighbor counts for less.
void weightedLikelihoods(const Front& F, Metrics& M)
{
    std::array<std::array<double, 8>, NN> W;
    std::array<double, NN> lo, V;
    std::array<bool, NN> audio;   // a symbol outside the audio says nothing
    std::vector<double> w;
    auto median = [](std::vector<double>& v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    for (int k = 0; k < NN; ++k) {
        std::array<double, 8> p;
        for (int t = 0; t < 8; ++t) p[t] = std::norm(F.cs[k][t]);
        std::sort(p.begin(), p.end());
        audio[k] = p[7] > 0;
        lo[k] = (p[0] + p[1] + p[2] + p[3] + p[4] + p[5]) / 6 / 0.62;
        if (audio[k]) w.push_back(lo[k]);
    }
    if (w.size() < 40) return;
    const double level = median(w);
    if (!(level > 0)) return;
    for (int k = 0; k < NN; ++k) {
        w.clear();
        for (int j = std::max(0, k - 1); j <= std::min(NN - 1, k + 1); ++j)
            if (audio[j]) w.push_back(lo[j]);
        V[k] = w.empty() ? level : std::max(median(w), 0.02 * level);
    }
    std::array<double, 8> U;
    for (int t = 0; t < 8; ++t) {
        w.clear();
        for (int k = 0; k < NN; ++k)
            if (audio[k]) w.push_back(std::norm(F.cs[k][t]) / V[k]);
        U[t] = std::clamp(median(w) / std::log(2.0), 0.5, 30.0);
    }
    for (int k = 0; k < NN; ++k)
        for (int t = 0; t < 8; ++t) {
            W[k][t] = V[k] * U[t];
            M.w[k][t] = audio[k] ? float(W[k][t]) : 0.f;
        }
    std::vector<double> all, top;
    for (int k = 0; k < NN; ++k) {
        if (!audio[k]) continue;
        double mx = 0;
        std::vector<double> row(W[k].begin(), W[k].end());
        for (int t = 0; t < 8; ++t) mx = std::max(mx, std::norm(F.cs[k][t]) / W[k][t]);
        top.push_back(mx * median(row));
        all.insert(all.end(), W[k].begin(), W[k].end());
    }
    const double mw = median(all), a2 = std::max(median(top) - mw, 0.3 * mw), a = std::sqrt(a2);
    auto lse = [](double x, double y) { return logAddExp(x, y); };
    for (int nsym : {1, 3}) {
        auto& out = nsym == 1 ? M.h : M.i;
        const int nt = 1 << (3 * nsym), nb = 3 * nsym;
        std::vector<double> L(nt);
        for (int ihalf = 0; ihalf < 2; ++ihalf)
            for (int k = 0; k < 29; k += nsym) {
                const int ks = ihalf == 0 ? k + 7 : k + 43;
                for (int i = 0; i < nt; ++i) {
                    std::complex<double> z(0, 0);
                    double den = 0;
                    for (int j = 0; j < nsym; ++j) {
                        const int s = std::min(ks + j, NN - 1), t = gray[(i >> (3 * (nsym - 1 - j))) & 7];
                        if (!audio[s]) continue;
                        z += std::complex<double>(F.cs[s][t]) / W[s][t];
                        den += 1 / W[s][t];
                    }
                    L[i] = logI0(2 * a * mag(z)) - a2 * den;
                }
                for (int ib = 0; ib < nb; ++ib) {
                    const int pos = 3 * k + ihalf * 87 + ib;
                    if (pos >= 174 || (ihalf == 0 && pos >= 87)) continue;
                    const int bit = nb - 1 - ib;
                    double l1 = -1e300, l0 = -1e300;
                    for (int i = 0; i < nt; ++i) {
                        if ((i >> bit) & 1) l1 = lse(l1, L[i]);
                        else l0 = lse(l0, L[i]);
                    }
                    out[pos] = float(std::clamp(l1 - l0, -25.0, 25.0));
                }
            }
    }
}

// With G, the symbols of an earlier transmission of the same message: their powers are added to F's (noncoherently).
Metrics metrics(const Front& F, int imetric, const Front* G = nullptr)
{
    const auto& cs = F.cs;
    if (G) imetric = 2;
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
                    if (nsym == 1) v = mag(cs[ks][gray[i3]]);
                    else if (nsym == 2) v = mag(cs[ks][gray[i2]] + cs[ks + 1][gray[i3]]);
                    else v = mag(cs[ks][gray[i1]] + cs[ks + 1][gray[i2]] + cs[ks + 2][gray[i3]]);
                    s2[i] = imetric == 2 ? v * v : v;
                    if (G) {
                        const auto& g = G->cs;
                        float u;
                        if (nsym == 1) u = mag(g[ks][gray[i3]]);
                        else if (nsym == 2) u = mag(g[ks][gray[i2]] + g[ks + 1][gray[i3]]);
                        else u = mag(g[ks][gray[i1]] + g[ks + 1][gray[i2]] + g[ks + 2][gray[i3]]);
                        s2[i] += u * u;
                    }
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
    if (imetric == 1 && !G) likelihoods(F, M);
    return M;
}

// What the audio says about a message that AP made. The assumed bits prove nothing, so this looks at what was received: how
// well the LLRs before the assumption agree with the bits of my call, of the DX call (or, type 2, of the rest) and with
// the rest, -1 to 1; the message's symbols whose tone is the strongest, and the share of the power on its tones.
struct Support {
    double my = 0, my29 = 0, dx = 0, rest = 0, notMy = 0, on = 0;   // my: with the message type's bits; my29: without
    int peak = 0;
    bool ok = false;
};

Support supportOf(const Front& F, const std::array<float, 174>& llr, const Bits174& cw, const std::array<int, NN>& tone)
{
    Support s;
    double agree[3] = {}, all[3] = {};   // my call, the DX call, the rest
    double three = 0, threeAll = 0;      // bits 74 to 76, the message type
    for (int i = 0; i < 174; ++i) {
        const double v = llr[i], a = cw[i] ? v : -v;
        const int g = i < 29 ? 0 : i < 58 ? 1 : 2;
        agree[g] += a;
        all[g] += std::fabs(v);
        if (i >= 74 && i < 77) { three += a; threeAll += std::fabs(v); }
    }
    int n = 0;
    for (int k = 0; k < NN; ++k) {
        float mx = 0, sum = 0;
        for (int t = 0; t < 8; ++t) {
            const float p = std::norm(F.cs[k][t]);
            mx = std::max(mx, p);
            sum += p;
        }
        if (!(sum > 0)) continue;
        const float p = std::norm(F.cs[k][tone[k]]);
        s.on += p / sum;
        s.peak += p >= mx;
        ++n;
    }
    const double free = all[1] + all[2] - threeAll;   // type 2 assumes my call and the message type
    if (n == 0 || !(all[0] > 0) || !(all[1] > 0) || !(all[2] > 0) || !(free > 0)) return s;
    s.my = (agree[0] + three) / (all[0] + threeAll);
    s.notMy = (agree[1] + agree[2] - three) / free;
    s.my29 = agree[0] / all[0];
    s.dx = agree[1] / all[1];
    s.rest = agree[2] / all[2];
    s.on /= n;
    s.ok = true;
    return s;
}

// Type 2 (my call assumed, nothing else): the weights separate 423 real messages to a call from 72 false ones to absent
// calls (tuning sets and recordings of ~/ft8-bench, study/ap2); held back it keeps 99% of 303 and rejects 37 of 40.
bool myCallSupported(const Support& s, float dmin)
{
    return s.ok && 2.33 * s.my + 91.7 * s.notMy + 0.436 * s.peak + 0.372 * dmin - 31.1 * s.on >= 95.1;
}

// Types 3 to 6 (my call and the DX call assumed, 4 to 6 the whole message): the same measures, weighed to separate 596 real
// messages from 285 false ones to stations that are absent or working someone else (tuning sets and recordings, study/dx).
// Held back it keeps 98% of 436 real ones of type 3 and rejects all 115 false ones; of types 4 to 6, 96% of 144 and 134 of
// 141. What it drops may still come from another pass or from a8.
bool dxCallSupported(const Support& s, int type)
{
    if (!s.ok) return false;
    // What the DX station sends to others: 67 real messages against 13 false ones; held back, 71 real (97% kept), 11 false (none kept)
    if (type == kApDxAny) return 0.199 * s.peak + 34.21 * s.rest + 6.12 * s.dx >= 37.8;
    if (type > kApDxAny) return 0.506 * s.peak + 12.45 * s.rest + 5.19 * s.dx >= 30.5;
    if (type == 3) return 0.370 * s.peak + 12.09 * s.rest + 3.35 * s.dx + 1.14 * s.my29 >= 22.15;
    return 0.295 * s.peak + 12.24 * s.rest + 5.06 * s.dx + 1.79 * s.my29 >= 16.8;
}

Try ft8bAt(const Big& big, const Cand& cand, int imetric, const Ctx& ctx, bool fine)
{
    Try r;
    const Ft8Options& opt = *ctx.opt;
    const Front F = frontEnd(big, cand.hz, cand.dt, fine);
    const double f1 = F.f1;
    const int ibest = F.ibest, nsync = F.nsync;
    r.nsync = nsync;
    int syncmin = imetric == 2 ? 7 : 6;
    if (opt.depth <= 2) syncmin = 8;
    if (nsync <= syncmin) return r;
    Metrics M = metrics(F, imetric);
    const bool weighted = opt.weighted == 2 || (opt.weighted == 1 && imetric == 2);
    if (weighted) weightedLikelihoods(F, M);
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
    if (opt.likelihoods && imetric == 1) {
        passes.push_back({&M.f, 0, false});
        passes.push_back({&M.g, 0, false});
    }
    if (weighted) {
        passes.push_back({&M.h, 0, false});
        passes.push_back({&M.i, 0, false});
    }
    for (int ip = 6; ip <= npasses; ++ip) {
        const int type = opt.apCqOnly ? 1 : kApTypes[prog][(ip - 4) / 2 - 1];
        passes.push_back({(ip - 5) % 2 == 1 ? &ma : &mc, type, false});
        if (type == 6 && opt.bothRr73) passes.push_back({(ip - 5) % 2 == 1 ? &ma : &mc, type, true});
    }
    // Beyond WSJT-X's standard decoder: the DX station's messages to others (the last ones in every progress state).
    // WSJT-X's multithreaded decoder (from JTDX) does this for RR73 and 73.
    if (opt.dxTrack && opt.ap && !opt.apCqOnly && ctx.ap.haveDx)
        for (const int type : {kApDxAny, kApDxRr73, kApDx73})
            for (const auto* set : {&ma, &mc}) {
                passes.push_back({set, type, false});
                if (type == kApDxRr73 && opt.bothRr73) passes.push_back({set, type, true});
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
            if (t >= kApDxAny) {
                for (int i = 29; i < 58; ++i) set(i, ctx.ap.sym[i]);
                if (t != kApDxAny) {
                    const int8_t* tail = t == kApDx73 ? k73 : p.ack ? kRr73Ack : kRr73;
                    for (int i = 0; i < 19; ++i) set(58 + i, 2 * tail[i] - 1);
                }
            }
            if (t <= 3 || t == kApDxAny) {
                set(74, -1); set(75, -1); set(76, 1);
            } else if (t < kApDxAny) {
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
        if (p.type == 2 ? opt.apCheck > 0 : p.type > 2 && opt.apCheck == 1) {
            const Support s = supportOf(F, *p.llr, d.cw, tonesOf(d.cw.data()));
            if (p.type == 2 ? !myCallSupported(s, d.dmin) : !dxCallSupported(s, p.type)) continue;
        }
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

Try ft8b(const Big& big, const Cand& cand, int imetric, const Ctx& ctx)
{
    Try r = ft8bAt(big, cand, imetric, ctx, ctx.opt->fineSync >= 1);
    if (!r.ok && ctx.opt->fineSync == 2) {
        Try o = ft8bAt(big, cand, imetric, ctx, false);
        if (o.ok || o.nsync > r.nsync) return o;
    }
    return r;
}

// ---- subtraction (subtractft8.f90) ----------------------------------------------------------------------------------

// ---- repeats: an undecoded signal plus the same station's next transmission ------------------------------------------
// Beyond WSJT-X 3.0.2 (its multithreaded decoder does this for CQs and replies to the operator): stations repeat a message
// they get no answer to. Each signal that sync finds but nothing decodes is kept with its symbols; 30 s later its symbol
// powers are added to those at the same place. Identical messages gain up to 3 dB; different ones fail the CRC.

void unitNoise(Front& F)
{
    std::vector<float> o;
    for (int k = 0; k < NN; ++k) {
        std::array<float, 8> p;
        for (int t = 0; t < 8; ++t) p[t] = std::norm(F.cs[k][t]);
        std::sort(p.begin(), p.end());
        for (int t = 0; t < 6; ++t) o.push_back(p[t]);
    }
    std::nth_element(o.begin(), o.begin() + o.size() / 2, o.end());
    const float sc = o[o.size() / 2] > 0 ? 1.f / std::sqrt(o[o.size() / 2] / float(std::log(2.0))) : 1.f;
    for (auto& r : F.cs)
        for (auto& v : r) v *= sc;
}

Try combineDecode(const Big& big, const Front& prev, const Ctx& ctx)
{
    Try r;
    Front F = frontEnd(big, prev.f1, prev.ibest / 200.0 - 0.5, ctx.opt->fineSync >= 1);
    r.nsync = F.nsync;
    if (F.nsync < 3) return r;
    unitNoise(F);
    const Metrics M = metrics(F, 2, &prev);
    for (const auto* set : {&M.a, &M.b, &M.c, &M.d, &M.e}) {
        Llr llr;
        std::copy(set->begin(), set->end(), llr.begin());
        DecodeOptions o;
        o.maxOsd = 2;
        const DecodeResult d = decode174(llr, nullptr, o);
        if (!d.ok || d.hardErrors < 0 || d.hardErrors > 36) continue;
        bool any = false;
        for (int i = 0; i < 174; ++i) any |= d.cw[i];
        if (!any || !acceptable(d.cw.data())) continue;
        r.ok = true;
        std::copy(d.cw.begin(), d.cw.begin() + 77, r.bits.begin());
        r.tone = tonesOf(r.bits.data());
        r.f1 = F.f1;
        r.ibest = F.ibest;
        r.hard = d.hardErrors;
        r.dmin = d.dmin;
        r.pass = 80;
        fitSignal(F.cd0.data(), r.tone, F.ibest, F.f1, r.tstart, r.f0);
        return r;
    }
    return r;
}

// Beyond WSJT-X: the last chance for a well-synced candidate, ordered statistics with triple flips.
Try deepDecode(const Big& big, const Cand& c, const Ctx& ctx)
{
    Try r;
    const Front F = frontEnd(big, c.hz, c.dt, ctx.opt->fineSync >= 1);
    r.nsync = F.nsync;
    if (F.nsync < ctx.opt->deepSync) return r;
    const Metrics M = metrics(F, 1);
    for (const auto* set : {&M.a, &M.f, &M.c}) {
        Llr llr;
        std::copy(set->begin(), set->end(), llr.begin());
        const DecodeResult d = osd174(llr, nullptr, 3);
        if (!d.ok || d.hardErrors < 0 || d.hardErrors > ctx.opt->deepMaxHard) continue;
        bool any = false;
        for (int i = 0; i < 174; ++i) any |= d.cw[i];
        if (!any || !acceptable(d.cw.data())) continue;
        r.ok = true;
        std::copy(d.cw.begin(), d.cw.begin() + 77, r.bits.begin());
        r.tone = tonesOf(r.bits.data());
        r.f1 = F.f1;
        r.ibest = F.ibest;
        r.hard = d.hardErrors;
        r.dmin = d.dmin;
        r.pass = 90;
        fitSignal(F.cd0.data(), r.tone, F.ibest, F.f1, r.tstart, r.f0);
        return r;
    }
    return r;
}

// Beyond WSJT-X: demodulation and decoding in turns, for a signal nothing else decodes. Belief propagation says how likely
// each tone of each symbol is; those tones, weighted by that, trace the signal's carrier (amplitude and phase, smoothed
// over `win` symbols, each symbol's own part left out); against that carrier the tones are judged again, now by phase too.
// A carrier that holds still for a second or more is worth 1 dB and more in simulation, one that flutters nothing.
Try iterativeDecode(const Big& big, const Cand& c, const Ctx& ctx)
{
    Try r;
    const Front F = frontEnd(big, c.hz, c.dt, true);
    r.nsync = F.nsync;
    if (F.nsync <= 6) return r;
    Metrics M;
    weightedLikelihoods(F, M);
    static const auto T = [] {
        std::array<float, NN> t{};
        for (int k = 0; k < NN; ++k) t[k] = (k - 39) * 0.16f;
        return t;
    }();
    static const std::array<int, 58> data = [] {
        std::array<int, 58> d{};
        for (int k = 0; k < 58; ++k) d[k] = k < 29 ? k + 7 : k + 14;
        return d;
    }();
    std::array<std::array<cf, 8>, NN> x{};   // in units of the noise
    std::array<bool, NN> audio{};
    for (int k = 0; k < NN; ++k)
        if (M.w[k][0] > 0) {
            audio[k] = true;
            for (int t = 0; t < 8; ++t) x[k][t] = F.cs[k][t] / std::sqrt(M.w[k][t]);
        }
    Llr first;
    std::copy(M.i.begin(), M.i.end(), first.begin());
    auto lse = [](float a, float b) { return logAddExp(a, b); };
    auto done = [&](const Bits174& cw, int hard, float dmin, int how) {
        if (hard > 36 || std::none_of(cw.begin(), cw.end(), [](uint8_t b) { return b != 0; }) || !acceptable(cw.data())) return false;
        r.ok = true;
        std::copy(cw.begin(), cw.begin() + 77, r.bits.begin());
        r.tone = tonesOf(r.bits.data());
        r.f1 = F.f1;
        r.ibest = F.ibest;
        r.hard = hard;
        r.dmin = dmin;
        r.pass = 100 + how;
        fitSignal(F.cd0.data(), r.tone, F.ibest, F.f1, r.tstart, r.f0);
        return true;
    };
    // disagreements with the first LLRs, as the other decodes count them
    auto errors = [&](const Bits174& cw, float& dmin) {
        int n = 0;
        dmin = 0;
        for (int i = 0; i < 174; ++i)
            if ((first[i] >= 0) != (cw[i] == 1)) { ++n; dmin += std::fabs(first[i]); }
        return n;
    };
    for (const int win : {8, 20}) {
        const float sigma = win * 0.16f / 2;
        std::array<float, NN> G{};
        for (int d = 1; d < NN; ++d) G[d] = std::exp(-0.5f * (d * 0.16f / sigma) * (d * 0.16f / sigma));
        Llr llr = first, z;
        Bits174 cw{};
        bpSoft(llr, 8, z, cw);
        for (int it = 0; it < 4; ++it) {
            Llr ext;
            for (int i = 0; i < 174; ++i) ext[i] = z[i] - llr[i];
            std::array<cf, NN> soft{};
            std::array<float, NN> w{};
            for (int a = 0; a < 3; ++a)
                for (int k = 0; k < 7; ++k)
                    if (audio[k + 36 * a]) { soft[k + 36 * a] = x[k + 36 * a][icos7[k]]; w[k + 36 * a] = 1; }
            for (int k = 0; k < 58; ++k) {
                const int s = data[k];
                if (!audio[s]) continue;
                std::array<float, 3> p1;
                for (int b = 0; b < 3; ++b) p1[b] = 1 / (1 + std::exp(-std::clamp(z[3 * k + b], -20.f, 20.f)));
                cf m(0, 0);
                float q2 = 0;
                for (int v = 0; v < 8; ++v) {
                    float q = 1;
                    for (int b = 0; b < 3; ++b) q *= (v >> (2 - b)) & 1 ? p1[b] : 1 - p1[b];
                    m += q * x[s][gray[v]];
                    q2 += q * q;
                }
                w[s] = q2;
                soft[s] = m * q2;
            }
            // what is left of the frequency offset, on the traced carrier in 2 or 4 parts
            const int parts = win < 15 ? 4 : 2;
            float bestF = 0, bestP = -1;
            for (int g = -24; g <= 24; ++g) {
                const float f = g * 0.025f;
                float p = 0;
                for (int q = 0; q < parts; ++q) {
                    cf s(0, 0);
                    for (int k = q * NN / parts; k < (q + 1) * NN / parts; ++k)
                        s += soft[k] * std::polar(1.f, float(-2 * M_PI) * f * T[k]);
                    p += std::norm(s);
                }
                if (p > bestP) { bestP = p; bestF = f; }
            }
            std::array<cf, NN> rot, h;
            std::array<float, NN> nv;
            for (int k = 0; k < NN; ++k) {
                rot[k] = std::polar(1.f, float(-2 * M_PI) * bestF * T[k]);
                soft[k] *= rot[k];
            }
            float err = 0, sw = 0, mnv = 0;
            for (int k = 0; k < NN; ++k) {
                cf s(0, 0);
                float d = 0, d2 = 0;
                for (int j = 0; j < NN; ++j) {
                    const float g = G[std::abs(j - k)];
                    s += g * soft[j];
                    d += g * w[j];
                    d2 += g * g * w[j];
                }
                d = std::max(d, 1e-6f);
                h[k] = s / d;
                nv[k] = d2 / (d * d);
                mnv += nv[k] / NN;
                if (w[k] > 0) err += w[k] * std::norm(soft[k] / w[k] - h[k]);
                sw += w[k];
            }
            const float more = 0.8f * std::max(sw > 0 ? err / sw - 1 - mnv : 0.f, 0.f);   // the carrier's own wander
            for (int k = 0; k < 58; ++k) {
                const int s = data[k];
                if (!audio[s]) { for (int b = 0; b < 3; ++b) llr[3 * k + b] = 0; continue; }
                const float s2 = 1 + nv[s] + more;
                std::array<float, 8> L;
                for (int v = 0; v < 8; ++v) {
                    const cf y = x[s][gray[v]] * rot[s];
                    L[v] = std::norm(y) - std::norm(y - h[s]) / s2;
                    for (int b = 0; b < 3; ++b) L[v] += ((v >> (2 - b)) & 1 ? 0.5f : -0.5f) * ext[3 * k + b];
                }
                for (int b = 0; b < 3; ++b) {
                    float l1 = -1e30f, l0 = -1e30f;
                    for (int v = 0; v < 8; ++v) {
                        if ((v >> (2 - b)) & 1) l1 = lse(l1, L[v]);
                        else l0 = lse(l0, L[v]);
                    }
                    llr[3 * k + b] = std::clamp(l1 - l0 - ext[3 * k + b], -25.f, 25.f);
                }
            }
            if (it < 3) {
                if (bpSoft(llr, 8, z, cw)) {
                    float dm;
                    const int hard = errors(cw, dm);
                    if (done(cw, hard, dm, it)) return r;
                    break;
                }
                continue;
            }
            DecodeOptions o;
            o.maxOsd = 2;
            const DecodeResult d = decode174(llr, nullptr, o);
            if (d.ok) {
                float dm;
                const int hard = errors(d.cw, dm);
                if (done(d.cw, hard, dm, 10 + d.how)) return r;
            }
        }
    }
    return r;
}

// ---- a8: every message the DX station may be sending the operator, against the waveform at the Rx frequency -----------
// (ft8_a8d.f90.) Each hypothesis is correlated coherently with the whole transmission at 200 Hz, its frequency found by an
// FFT of the product; the best one must sit within 5 Hz and look like it symbol by symbol. Both RR73 codings. Beyond WSJT-X:
// no other message may come closer to the best than runnerUp (1: no limit).

struct A8Try {
    bool ok = false;
    std::string text;
    std::array<int, NN> tone{};
    double tstart = 0, f0 = 0;
    float plog = 0;
};

A8Try a8Decode(const Big& big, const Station& st, bool bothRr73, int threads, float runnerUp)
{
    A8Try r;
    if (st.myCall.size() < 3 || st.hisCall.size() < 3 || st.hisGrid.size() < 4) return r;
    const double f1 = st.rxHz;
    std::vector<cf> cd(NFFT2);
    downsample(big, f1, cd.data());
    struct M { std::string text; std::array<uint8_t, 77> bits; };
    std::vector<M> msgs;
    auto add = [&](const std::string& t, bool ack) {
        const auto p = AetherSDR::ft8Pack77(t);
        if (!p.ok || p.undefined) return;
        std::array<uint8_t, 77> b{};
        for (int i = 0; i < 77; ++i) b[i] = uint8_t(p.bits[i]);
        if (ack) {
            if (p.i3 != 1) return;
            for (int i = 0; i < 15; ++i) b[59 + i] = (32403 >> (14 - i)) & 1;
        }
        msgs.push_back({t, b});
    };
    const std::string base = st.myCall + " " + st.hisCall, g4 = st.hisGrid.substr(0, 4);
    add(base, false);
    add(base + " RRR", false);
    add(base + " RR73", false);
    if (bothRr73) add(base + " RR73", true);
    add(base + " 73", false);
    add("CQ " + st.hisCall + " " + g4, false);
    add(base + " " + g4, false);
    char rpt[8];
    for (int s = -30; s <= 30; ++s) {
        std::snprintf(rpt, sizeof rpt, "%+03d", s);
        add(base + " " + rpt, false);
        add(base + " R" + rpt, false);
    }
    struct Best { float spk = 0, fpk = 0; int lag = 0; };
    std::vector<Best> best(msgs.size());
    constexpr int NW = NN * 32;
    parallel(int(msgs.size()), threads, [&](int m) {
        const auto tone = tonesOf(msgs[m].bits.data());
        const auto full = gfsk(tone.data(), NN, NSPS, 2.0, 0.0, false);
        std::vector<cf> w(NW), p(NFFT2);
        for (int i = 0; i < NW; ++i) w[i] = full[size_t(i) * 60];
        Best b;
        auto at = [&](int lag) {
            std::fill(p.begin(), p.end(), cf(0, 0));
            for (int i = 0; i < NW; ++i) {
                const int j = i + lag + 100;
                if (j >= 0 && j < NFFT2) p[i] = cd[j] * std::conj(w[i]);
            }
            fftc(p.data(), NFFT2, true);
            std::vector<float> sp(NFFT2);
            for (int i = 0; i < NFFT2; ++i) sp[i] = std::norm(p[i]);
            for (int i = 0; i < NFFT2; ++i) {   // 1-2-1 smoothing
                const float v = 0.25f * sp[(i + NFFT2 - 1) % NFFT2] + 0.5f * sp[i] + 0.25f * sp[(i + 1) % NFFT2];
                if (v > b.spk) { b.spk = v; b.lag = lag; b.fpk = (i <= NFFT2 / 2 ? i : i - NFFT2) * 200.f / NFFT2; }
            }
        };
        for (int lag = -200; lag <= 200; lag += 4) at(lag);
        const int c = b.lag;
        for (int lag = c - 8; lag <= c + 8; ++lag) at(lag);
        best[m] = b;
    });
    int bm = 0;
    for (size_t m = 1; m < msgs.size(); ++m)
        if (best[m].spk > best[bm].spk) bm = int(m);
    const Best& b = best[bm];
    if (std::fabs(b.fpk) > 5.f) return r;
    float second = 0;
    for (size_t m = 0; m < msgs.size(); ++m)
        if (msgs[m].bits != msgs[bm].bits) second = std::max(second, best[m].spk);
    if (second > runnerUp * b.spk) return r;
    // symbol by symbol, retuned to the found frequency
    const auto tone = tonesOf(msgs[bm].bits.data());
    double plog = 0, ssync = 0, ssig = 0, sbig = 0;
    int nhard = 0, nsum = 0;
    const int i00 = b.lag + 100;
    std::array<cf, 32> sym;
    for (int k = 0; k < NN; ++k) {
        const int i0 = 32 * k + i00;
        for (int i = 0; i < 32; ++i) {
            const int j = i0 + i;
            const double ph = -2 * M_PI * b.fpk * j / 200.0;
            sym[i] = (j >= 0 && j < NFFT2) ? cd[j] * cf(float(std::cos(ph)), float(std::sin(ph))) : cf(0, 0);
        }
        fftc(sym.data(), 32, true);
        std::array<float, 8> s8;
        float tot = 0;
        for (int t = 0; t < 8; ++t) tot += s8[t] = std::norm(sym[t]);
        if (tot > 0) { plog += std::log(s8[tone[k]] / tot); ++nsum; }
        const int pk = int(std::max_element(s8.begin(), s8.end()) - s8.begin());
        if (pk != tone[k]) ++nhard;
        const bool sync = k < 7 || (k >= 36 && k < 43) || k >= 72;
        (sync ? ssync : ssig) += s8[tone[k]];
        sbig += s8[pk];
    }
    if (nsum < NN) plog += (NN - nsum) * std::log(0.125);
    const double sigobig = sbig > 0 ? (ssync + ssig) / sbig : 0;
    if (nhard > 54 || plog < -159 || sigobig < 0.71) return r;
    // A message of the DX station to someone else fits all of mine about equally: with a close second, the fit must be better.
    if (second > 0.8f * b.spk && sigobig < 0.77) return r;
    r.ok = true;
    r.text = msgs[bm].text;
    r.tone = tone;
    r.plog = float(plog);
    double ts = 0, f0 = 0;
    fitSignal(cd.data(), tone, i00, f1, ts, f0);
    // fitSignal starts from i00 and fits the frequency offset itself
    r.tstart = ts;
    r.f0 = f0;
    return r;
}

// One subtracted signal: what was taken out of the audio, so that it can be put back and fitted again.
struct Model {
    int nstart = 0;
    std::vector<float> y;   // NFRAME samples from nstart
};

// Subtracts the signal of these tones starting at sample nstart: its slowly varying complex amplitude is the audio
// times the conjugate reference, smoothed over nfilt samples (jt9: 4000). Returns its power (input units).
double subtract(float* dd, const std::array<int, NN>& tone, double f0, int nstart, int nfilt = 4000, Model* model = nullptr,
                int nmax = NMAX)
{
    const std::vector<cf> ref = gfsk(tone.data(), NN, NSPS, 2.0, f0, false);
    if (model) model->nstart = nstart;
    return lpfSubtract(dd, nmax, ref, nstart, nfilt, model ? &model->y : nullptr, 0, NFRAME);
}

// The same with the signal's reference already made (gfsk of its tones at f0)
double subtract(float* dd, const std::vector<cf>& ref, int nstart, int nfilt, Model* model)
{
    if (model) model->nstart = nstart;
    return lpfSubtract(dd, NMAX, ref, nstart, nfilt, model ? &model->y : nullptr, 0, NFRAME);
}

void putBack(float* dd, const Model& m)
{
    for (int i = 0; i < int(m.y.size()); ++i) {
        const int j = m.nstart + i;
        if (j >= 0 && j < NMAX) dd[j] += m.y[i];
    }
}

struct Hyp {
    std::string text;
    Bits174 cw;
};

std::vector<Hyp> a7Hypotheses(const A7Entry& e, bool bothRr73)
{
    std::vector<Hyp> h;
    for (const auto& m : a7Messages(e, bothRr73)) h.push_back({m.text, encode(m.bits.data())});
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
    const Front F = frontEnd(big, e.hz, e.dt, opt.fineSync >= 1);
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
    if (std::getenv("FT8DEC_A7DEBUG"))
        std::fprintf(stderr, "a7 try %s %s %s at %.1f Hz %.2f s: nsync %d, best %.1f (%s), second %.1f\n", e.c1.c_str(),
                     e.c2.c_str(), e.grid.c_str(), e.hz, e.dt, F.nsync, best, bh ? bh->text.c_str() : "-", second);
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
    std::vector<Front> left[2];   // per sequence: signals sync found and nothing decoded
    long leftSlot[2] = {-100, -100};
};

Ft8Decoder::Ft8Decoder() : d(new Impl) {}
Ft8Decoder::~Ft8Decoder() = default;

// The noise for reported SNRs, per bin and per input sample in 6000 Hz: the slot's mean power in each bin once every
// decode is subtracted, then a low point of those within 300 Hz. As jt9's baseline (the lower envelope of the slot's
// mean spectrum), and unlike the decoder's own noise estimate (a 10% point over time, robust to stations but low in
// band noise that comes and goes), it counts crashes and fading noise as WSJT-X does.
std::vector<float> reportNoise(const float* residual, int samples = NMAX)
{
    const int rows = samples >= NMAX ? NHSYM : std::clamp((samples - NSPS) / NSTEP + 1, 10, NHSYM);
    const Spectrum sp = spectrum(residual, samples);
    static const double pct = [] { const char* e = std::getenv("FT8DEC_SNR_PCT"); return e ? std::atof(e) : 0.3; }();
    std::vector<float> q(NH1), w, noise(NH1);
    for (int i = 1; i <= NH1; ++i) {
        double sum = 0;
        for (int m = 1; m <= rows; ++m) sum += sp.at(i, m);
        q[i - 1] = float(sum / rows * 90000.0 / NSPS);
    }
    for (int i = 0; i < NH1; ++i) {
        w.clear();
        for (int k = std::max(0, i - 96); k <= std::min(NH1 - 1, i + 96); ++k) w.push_back(q[k]);
        const size_t at = std::min(w.size() - 1, size_t(w.size() * pct));
        std::nth_element(w.begin(), w.begin() + at, w.end());
        noise[i] = w[at];
    }
    return noise;
}

std::vector<Ft8Decode> Ft8Decoder::decode(const float* audio, long slot, const Ft8Options& opt, const Station& st,
                                          int stop, const std::atomic<bool>* cancel, const SoFar& sofar)
{
    AetherSDR::ft8SetStation(d->book, st.myCall, st.hisCall);
    // An early stage (stop > 0) decodes the slot's first `stop` samples: the passes, a7 and a8, no refinement, and it
    // leaves the decoder's memory of earlier slots as it was. The final decode is the same with or without one.
    const bool early = stop > 0 && stop < NMAX;
    const int len = early ? stop : NMAX;
    std::vector<float> dd(audio, audio + NMAX);
    if (early) std::fill(dd.begin() + len, dd.end(), 0.f);
    auto cancelled = [&] { return early && cancel && cancel->load(); };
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
    // An early stage makes no decode that assumes the message is for the operator (AP types 2-6): with the end of
    // the slot missing they came out false (bench, 2026-12-29: 5 early-only, all false, as K5PTB GU1BLT AJ17 in
    // noise). The final stage tries them on the whole slot. a8 (the QSO's expected messages) still runs.
    if (early) ctx.ap.haveMy = false;
    const int threads = opt.threads > 0 ? opt.threads : std::max(1u, std::thread::hardware_concurrency());
    std::vector<Ft8Decode> out;
    struct Sig {
        std::array<int, NN> tone;
        double f0;
        int nstart;
        double snr;
        Model model;
        double power = 0;   // fitted signal power, per input sample
        std::array<uint8_t, 77> bits{};
        bool checkable = false;   // a free decode (not a7 or a8): held to plausibleWeak again at the reported SNR
    };
    std::vector<Sig> sigs;   // everything subtracted, duplicates included
    const float syncmin = opt.depth <= 2 ? 2.1f : 1.3f;
    // Each subtracted signal's reference waveform (gfsk of its tones at f0), kept for the refits: it depends only on
    // the tones and f0, not on the audio, so a pass makes them in parallel; the subtractions run one after another.
    // refs[i] is sigs[i]'s (1.2 MB a signal).
    std::vector<std::vector<cf>> refs;
    auto take = [&](const std::array<int, NN>& tone, double f0, double tstart, const Spectrum& sp,
                    std::vector<cf>&& ready = {}) {
        Sig g{tone, f0, nint(tstart * 12000), 0, {}};
        std::vector<cf> ref = ready.empty() ? gfsk(tone.data(), NN, NSPS, 2.0, f0, false) : std::move(ready);
        if (opt.refine) g.model.nstart = g.nstart;
        const double p = lpfSubtract(dd.data(), len, ref, g.nstart, 4000, opt.refine ? &g.model.y : nullptr, 0, NFRAME);
        if (opt.refine) {
            refs.resize(sigs.size());
            refs.push_back(std::move(ref));
        }
        const int bin = std::clamp(nint((f0 + 22) / kDf) - 1, 0, NH1 - 1);
        g.snr = 10 * std::log10(std::max(p, 1e-12) / (std::max(sp.noise[bin], 1e-12f) * 2500.0 / 6000.0));
        g.power = p;
        sigs.push_back(std::move(g));
        return sigs.back().snr;
    };
    auto known = [&](const std::string& m) {
        return std::any_of(out.begin(), out.end(), [&](const Ft8Decode& x) { return x.message == m; });
    };
    // A decode: subtracted, and reported unless it is known or not plausible
    auto accept = [&](const Try& t, const Spectrum& sp, int passNo, std::vector<cf>&& ref = {}) {
        if (t.ap >= 1 && opt.weakCheck && !opt.contest && rGridBits(t.bits.data())) return 0;   // before it is subtracted
        const double snr = take(t.tone, t.f0, t.tstart, sp, std::move(ref));
        if (t.nsync <= 10 && snr < -25) return 0;
        bool ok = false;
        const std::string m = AetherSDR::ft8Unpack77(d->book, std::vector<int>(t.bits.begin(), t.bits.end()), ok);
        if (!ok || known(m)) return 0;
        if (opt.weakCheck && snr < -10 && !plausibleWeak(m, t.bits.data(), opt.contest, opt.hound, snr)) return 0;
        sigs.back().bits = t.bits;
        sigs.back().checkable = true;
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
        return 1;
    };
    // One pass: candidates on the audio as it now is, decoded in parallel, then subtracted in order (as jt9).
    // gate > 0: decode on the slot's first `gate` samples only (jt9 decodes at 11.8 s too, before late interference)
    auto pass = [&](int imetric, int passNo, int gate = 0) {
        std::vector<float> gated;
        if (gate > 0) {
            gated = dd;
            std::fill(gated.begin() + gate, gated.end(), 0.f);
        } else if (gate < 0) {   // decode on what follows the first -gate samples
            gated = dd;
            std::fill(gated.begin(), gated.begin() - gate, 0.f);
        }
        const float* src = gate != 0 ? gated.data() : dd.data();
        const Spectrum spg = gate != 0 ? spectrum(src, NMAX, threads) : spectrum(src, len, threads);
        const std::vector<Cand> cands = candidates(spg, opt.lowHz, opt.highHz, syncmin, st.rxHz, 1000, opt.secondStart);
        const Spectrum sp = gate != 0 ? spectrum(dd.data(), len, threads) : spg;   // the noise for SNRs: from the whole slot
        const Big big(src);
        std::vector<Try> tries(cands.size());
        parallel(int(cands.size()), threads, [&](int i) { tries[i] = ft8b(big, cands[i], imetric, ctx); });
        if (std::getenv("FT8DEC_TRACEALL"))
            for (size_t i = 0; i < cands.size(); ++i)
                std::fprintf(stderr, "C %d %.2f %.3f %.3f %d %d\n", passNo, cands[i].hz, cands[i].dt, cands[i].sync, tries[i].nsync,
                             tries[i].ok ? 1 : 0);
        if (const char* tr = std::getenv("FT8DEC_TRACE")) {   // "hz,dt": what happened near there
            const double th = std::atof(tr), td = std::atof(std::strchr(tr, ',') ? std::strchr(tr, ',') + 1 : "0");
            std::fprintf(stderr, "pass %d: %zu candidates\n", passNo, cands.size());
            for (size_t i = 0; i < cands.size(); ++i)
                if (std::fabs(cands[i].hz - th) < 8 && std::fabs(cands[i].dt + 0.04 - td) < 0.3)
                {
                    std::fprintf(stderr, "  cand %zu/%zu hz %.1f dt %.2f sync %.2f -> %s nsync %d\n", i, cands.size(), cands[i].hz,
                                 cands[i].dt, cands[i].sync, tries[i].ok ? "decoded" : "no", tries[i].nsync);
                    if (const char* truth = std::getenv("FT8DEC_TRUTH")) {   // which symbols are wrong, and how strong each is
                        const auto pk = AetherSDR::ft8Pack77(truth);
                        std::array<uint8_t, 77> b{};
                        for (int k = 0; k < 77; ++k) b[k] = uint8_t(pk.bits[k]);
                        const auto tone = tonesOf(b.data());
                        const Front F = frontEnd(big, cands[i].hz, cands[i].dt, opt.fineSync >= 1);
                        std::string row;
                        for (int k = 0; k < NN; ++k) {
                            int best = 0;
                            for (int t = 1; t < 8; ++t)
                                if (std::abs(F.cs[k][t]) > std::abs(F.cs[k][best])) best = t;
                            row += best == tone[k] ? '.' : 'x';
                        }
                        std::string pw;
                        for (int k = 0; k < NN; ++k) {
                            float sig = std::norm(F.cs[k][tone[k]]), oth = 0;
                            for (int t = 0; t < 8; ++t)
                                if (t != tone[k]) oth += std::norm(F.cs[k][t]) / 7;
                            const float r = 10 * std::log10((sig + 1e-12f) / (oth + 1e-12f));
                            pw += r > 10 ? '#' : r > 5 ? '+' : r > 0 ? '-' : ' ';
                        }
                        std::fprintf(stderr, "    f1 %.2f ibest %d\n    wrong: %s\n    s/o:   %s\n", F.f1, F.ibest, row.c_str(), pw.c_str());
                    }
                }
        }
        // AP for the operator (types 2-6) waits until this pass's decodes are subtracted: next to a strong station a
        // real signal can come out as a reply to you (20 m, 16:20:45: K2CD K7LNY R-11 read as K5PTB BM4FKM R RQ99).
        // The pass tries those candidates again on its audio without its other decodes, with the same metric.
        int fresh = 0;
        std::vector<size_t> later, now;
        for (size_t i = 0; i < tries.size(); ++i) {
            const Try& t = tries[i];
            if (!t.ok) continue;
            if (assumesCall(t.ap) && (passNo == 1 || passNo == 41 || passNo == 42))
                later.push_back(i);
            else
                now.push_back(i);
        }
        std::vector<std::vector<cf>> nref(now.size());
        parallel(int(now.size()), threads, [&](int k) {
            const Try& t = tries[now[k]];
            if (!(t.ap >= 1 && opt.weakCheck && !opt.contest && rGridBits(t.bits.data())))
                nref[k] = gfsk(t.tone.data(), NN, NSPS, 2.0, t.f0, false);
        });
        for (size_t k = 0; k < now.size(); ++k) fresh += accept(tries[now[k]], sp, passNo, std::move(nref[k]));
        if (!later.empty()) {
            if (gate > 0) {
                gated = dd;
                std::fill(gated.begin() + gate, gated.end(), 0.f);
            } else if (gate < 0) {
                gated = dd;
                std::fill(gated.begin(), gated.begin() - gate, 0.f);
            }
            const Big again(gate != 0 ? gated.data() : dd.data());
            std::vector<Try> redo(later.size());
            parallel(int(later.size()), threads, [&](int k) { redo[k] = ft8b(again, cands[later[k]], imetric, ctx); });
            for (const Try& t : redo)
                if (t.ok) fresh += accept(t, sp, passNo);
        }
        return fresh;
    };
    auto a7 = [&]() {
        if (!opt.ap || !opt.a7 || prev.empty()) return 0;
        const Spectrum sp = spectrum(dd.data(), len, threads);
        const Big big(dd.data());
        std::vector<A7Try> tries(prev.size());
        if (std::getenv("FT8DEC_A7DEBUG"))
            for (const auto& e : prev) std::fprintf(stderr, "a7 entry %s %s %s %.1f Hz%s\n", e.c1.c_str(), e.c2.c_str(), e.grid.c_str(), e.hz, e.used ? " (used)" : "");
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
        refs.resize(sigs.size());   // take() made them; any it did not are made here
        std::vector<int> missing;
        for (size_t i = 0; i < sigs.size(); ++i)
            if (refs[i].empty()) missing.push_back(int(i));
        parallel(int(missing.size()), threads, [&](int k) {
            const Sig& g = sigs[missing[k]];
            refs[missing[k]] = gfsk(g.tone.data(), NN, NSPS, 2.0, g.f0, false);
        });
        std::vector<int> order(sigs.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return sigs[x].snr > sigs[y].snr; });
        for (int i : order) {
            Sig& g = sigs[i];
            putBack(dd.data(), g.model);
            subtract(dd.data(), refs[i], g.nstart, g.snr > opt.fastAbove ? opt.fastFilter : 4000, &g.model);
        }
    };

    // FT8DEC_PHASES: each phase's time on stderr, for speed work
    static const bool phases = std::getenv("FT8DEC_PHASES") != nullptr;
    auto t0 = std::chrono::steady_clock::now();
    auto ph = [&](const char* what) {
        if (!phases) return;
        const auto t = std::chrono::steady_clock::now();
        std::fprintf(stderr, "phase %ld %s %.0f ms, %zu decodes\n", slot, what, std::chrono::duration<double, std::milli>(t - t0).count(), out.size());
        t0 = t;
    };
    // What the slot's decodes are reported as: SNRs against the noise left in the slot (the decoder's gates keep their own
    // estimate), and a last look at each; one that fails it loses its message.
    auto report = [&](std::vector<Ft8Decode>& v) {
        if (v.empty()) return;
        const std::vector<float> noise = reportNoise(dd.data(), len);
        // Noise in the fit, against the noise in 2500 Hz: 2 |a|^2 of the amplitude, averaged over 60-sample blocks and
        // then a cos^2 window of 4000 samples (subtract's nfilt), so 2 / 60 * sum w^2 / (sum w)^2, times 6000 / 2500.
        static const double fitNoise = [] {
            const double hw = 4000 / 2.0 / 60;
            double s1 = 0, s2 = 0;
            for (int j = -int(hw); j <= int(hw); ++j) {
                const double w = std::pow(std::cos(M_PI * j / (2 * hw)), 2);
                s1 += w;
                s2 += w * w;
            }
            const char* e = std::getenv("FT8DEC_SNR_FITNOISE");
            return e ? std::atof(e) : 2.0 / 60 * s2 / (s1 * s1) * 6000.0 / 2500.0;
        }();
        for (Ft8Decode& r : v) {
            const int nstart = nint((r.dt + 0.5) * 12000);
            const Sig* g = nullptr;
            for (const Sig& x : sigs)
                if (std::fabs(x.f0 - r.hz) < 0.01 && std::abs(x.nstart - nstart) <= 1) { g = &x; break; }
            if (!g) continue;
            const int bin = std::clamp(nint((g->f0 + 22) / kDf) - 1, 0, NH1 - 1);
            // the fitted power holds the noise the smoothed amplitude lets through: take it off (jt9's "- 1")
            const double ratio = g->power / (std::max(noise[bin], 1e-12f) * 2500.0 / 6000.0) - fitNoise;
            const double snr = 10 * std::log10(std::max(ratio, 1e-3));
            r.snr = std::max(r.ap == 8 ? -30 : -25, nint(snr));
            // The plausibility check again, now that the SNR is right (the decoder's own estimate reads high in band
            // noise, which let rare message types through), and an EU VHF contest message with neither call known
            const std::string was = r.message;
            if (r.ap >= 1 && opt.weakCheck && !opt.contest && rGrid(r.message)) r.message.clear();
            if (g->checkable && opt.weakCheck &&
                ((snr < -10 && !plausibleWeak(r.message, g->bits.data(), opt.contest, opt.hound, snr)) ||
                 (!opt.contest && noCallKnown(r.message, g->bits.data()))))
                r.message.clear();
            if (std::getenv("FT8DEC_DEBUG"))
                std::fprintf(stderr, "report %s: %.1f dB%s\n", was.c_str(), snr, r.message.empty() ? " (dropped)" : "");
        }
        // An AP decode that assumed the message is for the operator (types 2-6), lying on a signal something else
        // decoded (within 3 Hz and 0.3 s), is a false one: the other decode explains that signal.
        for (Ft8Decode& r : v) {
            if (!assumesCall(r.ap) || r.message.empty()) continue;
            for (const Ft8Decode& x : v)
                if (&x != &r && !x.message.empty() && !assumesCall(x.ap) && std::fabs(x.hz - r.hz) <= 3 &&
                    std::fabs(x.dt - r.dt) <= 0.3f) {
                    if (std::getenv("FT8DEC_DEBUG"))
                        std::fprintf(stderr, "dropped %s: on the signal of %s\n", r.message.c_str(), x.message.c_str());
                    r.message.clear();
                    break;
                }
        }
    };
    auto dropEmpty = [](std::vector<Ft8Decode>& v) {
        v.erase(std::remove_if(v.begin(), v.end(), [](const Ft8Decode& r) { return r.message.empty(); }), v.end());
    };
    // The final stage hands over what it has before each slow step, so that a slow computer does not hold a reply back.
    // Before the refinement only the messages with my call: the noise still holds what neighbors left, so SNRs read low
    // there (3 to 6 dB for one in twenty), which is worth it only for a reply.
    auto sendSoFar = [&](bool mine) {
        if (early || !sofar) return;
        auto toMe = [&](const Ft8Decode& r) {
            return st.myCall.size() >= 3 && (" " + r.message + " ").find(" " + st.myCall + " ") != std::string::npos;
        };
        if (mine ? std::none_of(out.begin(), out.end(), toMe) : out.empty()) return;
        std::vector<Ft8Decode> v = out;
        report(v);
        dropEmpty(v);
        if (mine) v.erase(std::remove_if(v.begin(), v.end(), [&](const Ft8Decode& r) { return !toMe(r); }), v.end());
        sofar(v);
        ph("send so far");
    };
    ph("setup");
    if (opt.carriers) {
        const int nc = removeCarriers(dd.data(), opt.lowHz, opt.highHz);
        if (std::getenv("FT8DEC_DEBUG")) std::fprintf(stderr, "slot %ld: %d carriers removed\n", slot, nc);
    }
    ph("carriers");
    if (!early && opt.earlyPass && opt.depth >= 2) pass(1, 41, 41 * 3456);
    ph("pass 41");
    if (!early && opt.latePass && opt.depth >= 2) pass(1, 42, -42000);
    ph("pass 42");
    const int npass = opt.depth == 1 ? 2 : 3;
    for (int ipass = 1; ipass <= npass && !cancelled(); ++ipass) {
        if (ipass == 3 && out.empty()) continue;
        pass(ipass == 1 ? 1 : 2, ipass);
        ph(ipass == 1 ? "pass 1" : ipass == 2 ? "pass 2" : "pass 3");
    }
    if (!cancelled()) a7();
    ph("a7");
    if (opt.refine) sendSoFar(true);
    for (int k = 0; !early && opt.refine && k < opt.extraPasses; ++k) {
        refine();
        ph("refine");
        const int n = pass(2, 4 + k) + a7();
        ph("pass");
        if (n == 0) break;
    }
    if (!cancelled() && opt.ap && opt.a8 && st.hisCall.size() >= 3 && st.hisGrid.size() >= 4 &&
        std::none_of(out.begin(), out.end(), [&](const Ft8Decode& x) { return x.message.find(st.hisCall) != std::string::npos; })) {
        const Spectrum sp = spectrum(dd.data(), len, threads);
        const Big big(dd.data());
        const A8Try t = a8Decode(big, st, opt.bothRr73, threads, early && opt.apCheck == 1 ? 0.9f : 1.f);   // early: the final stage tries again
        if (t.ok && !known(t.text)) {
            const double snr = take(t.tone, t.f0, t.tstart, sp);
            Ft8Decode r;
            r.message = t.text;
            r.snr = std::max(-30, nint(snr));
            r.dt = float(t.tstart - 0.5);
            r.hz = float(t.f0);
            r.ap = 8;
            r.pass = 85;
            out.push_back(r);
            remember(r.message, r.dt, r.hz);
        }
    }
    ph("a8");
    if (opt.iterative && opt.depth >= 3) sendSoFar(false);
    // Last, on what is left: demodulation and decoding in turns, then a normal pass if that took anything out
    for (int k = 0; !early && opt.iterative && opt.depth >= 3 && k < 3; ++k) {
        const Spectrum sp = spectrum(dd.data(), len, threads);
        const std::vector<Cand> cands = candidates(sp, opt.lowHz, opt.highHz, syncmin, st.rxHz, 1000, opt.secondStart);
        const Big big(dd.data());
        std::vector<Try> tries(cands.size());
        parallel(int(cands.size()), threads, [&](int i) { tries[i] = iterativeDecode(big, cands[i], ctx); });
        int fresh = 0;
        for (const Try& t : tries)
            if (t.ok) fresh += accept(t, sp, 100);
        ph("iterative");
        if (!fresh) break;
        if (opt.refine) refine();
        pass(2, 101);
        a7();
        ph("pass after it");
    }
    if (!early && opt.deep) {
        const Spectrum sp = spectrum(dd.data(), len, threads);
        const std::vector<Cand> cands = candidates(sp, opt.lowHz, opt.highHz, syncmin, st.rxHz, 300, opt.secondStart);
        const Big big(dd.data());
        std::vector<Try> tries(cands.size());
        parallel(int(cands.size()), threads, [&](int i) { tries[i] = deepDecode(big, cands[i], ctx); });
        for (const Try& t : tries) {
            if (!t.ok) continue;
            const double snr = take(t.tone, t.f0, t.tstart, sp);
            bool ok = false;
            const std::string m = AetherSDR::ft8Unpack77(d->book, std::vector<int>(t.bits.begin(), t.bits.end()), ok);
            if (!ok || known(m)) continue;
            if (opt.weakCheck && snr < -10 && !plausibleWeak(m, t.bits.data(), opt.contest, opt.hound, snr)) continue;
            sigs.back().bits = t.bits;
            sigs.back().checkable = true;
            Ft8Decode r;
            r.message = m;
            r.snr = std::max(-25, nint(snr));
            r.dt = float(t.tstart - 0.5);
            r.hz = float(t.f0);
            r.hardErrors = t.hard;
            r.dmin = t.dmin;
            r.pass = 90;
            out.push_back(r);
            remember(m, r.dt, r.hz);
        }
    }
    ph("deep");
    if (!early && opt.combine) {
        auto near = [&](double hz) {
            return std::any_of(out.begin(), out.end(), [&](const Ft8Decode& x) { return std::fabs(x.hz - hz) < 3; });
        };
        if (d->leftSlot[seq] == slot - 2 && !d->left[seq].empty()) {
            const Spectrum sp = spectrum(dd.data(), len, threads);
            const Big big(dd.data());
            const auto& L = d->left[seq];
            std::vector<Try> tries(L.size());
            parallel(int(L.size()), threads, [&](int i) {
                if (!near(L[i].f1)) tries[i] = combineDecode(big, L[i], ctx);
            });
            for (const Try& t : tries) {
                if (!t.ok) continue;
                const double snr = take(t.tone, t.f0, t.tstart, sp);
                bool ok = false;
                const std::string m = AetherSDR::ft8Unpack77(d->book, std::vector<int>(t.bits.begin(), t.bits.end()), ok);
                if (!ok || known(m)) continue;
                if (opt.weakCheck && snr < -10 && !plausibleWeak(m, t.bits.data(), opt.contest, opt.hound, snr)) continue;
                sigs.back().bits = t.bits;
                sigs.back().checkable = true;
                Ft8Decode r;
                r.message = m;
                r.snr = std::max(-25, nint(snr));
                r.dt = float(t.tstart - 0.5);
                r.hz = float(t.f0);
                r.ap = 0;
                r.hardErrors = t.hard;
                r.dmin = t.dmin;
                r.pass = 80;
                out.push_back(r);
                remember(m, r.dt, r.hz);
            }
        }
        // keep this slot's undecoded signals for the next transmission
        const Spectrum sp = spectrum(dd.data(), len, threads);
        const std::vector<Cand> cands = candidates(sp, opt.lowHz, opt.highHz, syncmin, st.rxHz, 300, opt.secondStart);
        const Big big(dd.data());
        std::vector<Front> fronts(cands.size());
        std::vector<char> keep(cands.size(), 0);
        parallel(int(cands.size()), threads, [&](int i) {
            if (near(cands[i].hz)) return;
            fronts[i] = frontEnd(big, cands[i].hz, cands[i].dt, opt.fineSync >= 1);
            if (fronts[i].nsync < 5) return;
            fronts[i].cd0.clear();
            fronts[i].cd0.shrink_to_fit();
            unitNoise(fronts[i]);
            keep[i] = 1;
        });
        d->left[seq].clear();
        for (size_t i = 0; i < cands.size(); ++i)
            if (keep[i]) d->left[seq].push_back(std::move(fronts[i]));
        d->leftSlot[seq] = slot;
    }
    report(out);
    for (const Ft8Decode& r : out)
        if (r.message.empty())
            now.erase(std::remove_if(now.begin(), now.end(), [&](const A7Entry& e) { return e.hz == r.hz && e.dt == r.dt; }), now.end());
    dropEmpty(out);
    ph("combine + report");
    if (early) return out;
    d->a7[seq] = now;
    d->a7Slot[seq] = slot;
    if (const char* f = std::getenv("FT8DEC_RESIDUE")) {   // for study: the audio after all subtractions
        if (FILE* fp = std::fopen(f, "wb")) { std::fwrite(dd.data(), sizeof(float), dd.size(), fp); std::fclose(fp); }
    }
    return out;
}

}  // namespace dec
