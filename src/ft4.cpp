// FT4 receive; see ft4.h. Derived from WSJT-X (GPL-3.0); WSJT-X and its modes are Copyright (C) 2001-2026 by Joseph
// Taylor, K1JT, and other members of the WSJT Development Group.
#include "ft4.h"

#include "Ft4Encode.h"
#include "common.h"
#include "dsp.h"
#include "ldpc.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numeric>

namespace dec {
namespace {

constexpr int NSPS = 576, NN = 103, NMAX = 72576, NFFT1 = 2304, NH1 = 1152, NSTEP = 576, NHSYM = 122;
constexpr int NSS = 32, NDMAX = NMAX / 18, NFRAME = (NN + 2) * NSPS;
constexpr double FS2 = 12000.0 / 18;
constexpr int gray4[4] = {0, 1, 3, 2};
constexpr int icos4[4][4] = {{0, 1, 3, 2}, {1, 0, 2, 3}, {2, 3, 1, 0}, {3, 2, 0, 1}};
constexpr uint8_t rvec[77] = {0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 1, 0,
                              1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 0, 1,
                              0, 1, 0, 1, 0, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1};
const float kDf1 = 12000.f / NFFT1;

int nint(double x) { return int(std::lround(x)); }

struct Cand {
    float hz, speak;
};

// ---- candidates (getcandidates4.f90, ft4_baseline.f90) --------------------------------------------------------------

std::vector<double> polyfit4(const std::vector<double>& x, const std::vector<double>& y)
{
    // Least squares for a degree-4 polynomial; x scaled for conditioning.
    const double sc = 500.0;
    double A[5][6] = {};
    for (size_t k = 0; k < x.size(); ++k) {
        double p[5];
        p[0] = 1;
        for (int i = 1; i < 5; ++i) p[i] = p[i - 1] * x[k] / sc;
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) A[i][j] += p[i] * p[j];
            A[i][5] += p[i] * y[k];
        }
    }
    for (int c = 0; c < 5; ++c) {
        int piv = c;
        for (int r = c + 1; r < 5; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        std::swap(A[c], A[piv]);
        if (std::fabs(A[c][c]) < 1e-30) return {};
        for (int r = 0; r < 5; ++r) {
            if (r == c) continue;
            const double f = A[r][c] / A[c][c];
            for (int j = c; j < 6; ++j) A[r][j] -= f * A[c][j];
        }
    }
    std::vector<double> a(5);
    for (int i = 0; i < 5; ++i) a[i] = A[i][5] / A[i][i] / std::pow(sc, i);
    return a;
}

struct Spec4 {
    std::vector<float> noise;   // per bin (5.2 Hz): the noise variance of one input sample
};

std::vector<Cand> candidates4(const float* dd, int fa, int fb, int nfqso, Spec4& sp)
{
    static const std::vector<float> win = [] {
        std::vector<float> w(NFFT1);
        for (int i = 0; i < NFFT1; ++i)
            w[i] = float(0.3635819 - 0.4891775 * std::cos(2 * M_PI * i / NFFT1) + 0.1365995 * std::cos(4 * M_PI * i / NFFT1) -
                         0.0106411 * std::cos(6 * M_PI * i / NFFT1));
        return w;
    }();
    std::vector<float> savg(NH1 + 1, 0.f), x(NFFT1);
    std::vector<std::vector<float>> s(NH1 + 1);
    std::vector<cf> cx(NFFT1 / 2 + 1);
    int nfr = 0;
    for (int j = 1; j <= NHSYM; ++j) {
        const int ia = (j - 1) * NSTEP;
        if (ia + NFFT1 > NMAX) break;
        for (int i = 0; i < NFFT1; ++i) x[i] = dd[ia + i] / 300.f * win[i];
        fftr(x.data(), NFFT1, cx.data());
        for (int i = 1; i <= NH1; ++i) {
            const float p = std::norm(cx[i]);
            savg[i] += p;
            s[i].push_back(p);
        }
        ++nfr;
    }
    // noise, as for FT8: the 10% point over time per bin, then the 30% point within 300 Hz
    double w2 = 0;
    for (float v : win) w2 += double(v) * v;
    std::vector<float> q(NH1 + 1, 0.f);
    for (int i = 1; i <= NH1; ++i) {
        auto v = s[i];
        std::nth_element(v.begin(), v.begin() + v.size() / 10, v.end());
        q[i] = float(v[v.size() / 10] / 0.10536 * 90000.0 / w2);
    }
    sp.noise.assign(NH1 + 1, 0.f);
    for (int i = 1; i <= NH1; ++i) {
        std::vector<float> w;
        for (int k = std::max(1, i - 58); k <= std::min(NH1, i + 58); ++k) w.push_back(q[k]);
        std::nth_element(w.begin(), w.begin() + w.size() * 3 / 10, w.end());
        sp.noise[i] = w[w.size() * 3 / 10];
    }
    for (int i = 1; i <= NH1; ++i) savg[i] /= std::max(nfr, 1);
    std::vector<float> savsm(NH1 + 1, 0.f);
    for (int i = 8; i <= NH1 - 7; ++i) {
        float t = 0;
        for (int k = i - 7; k <= i + 7; ++k) t += savg[k];
        savsm[i] = t / 15.f;
    }
    int nfa = int(fa / kDf1), nfb = int(fb / kDf1);
    nfa = std::max(nfa, nint(200.0 / kDf1));
    nfb = std::min(nfb, nint(4910.0 / kDf1));
    // baseline: a polynomial through the lowest 10% of each of ten segments, in dB
    const int ia = std::max(nint(200.0 / kDf1), nfa), ib = std::min(NH1, nfb);
    if (ib - ia < 20) return {};
    std::vector<double> sdb(NH1 + 1, 0.0), px, py;
    for (int i = ia; i <= ib; ++i) sdb[i] = 10 * std::log10(std::max(savg[i], 1e-30f));
    const int nlen = (ib - ia + 1) / 10, i0 = (ib - ia + 1) / 2;
    for (int n = 1; n <= 10; ++n) {
        const int ja = ia + (n - 1) * nlen;
        std::vector<double> seg(sdb.begin() + ja, sdb.begin() + ja + nlen);
        std::sort(seg.begin(), seg.end());
        const double base = seg[std::clamp(nint(nlen * 0.10), 1, nlen) - 1];
        for (int i = ja; i < ja + nlen; ++i)
            if (sdb[i] <= base && px.size() < 1000) { px.push_back(i - i0); py.push_back(sdb[i]); }
    }
    const auto a = polyfit4(px, py);
    if (a.empty()) return {};
    std::vector<Cand> c;
    std::vector<float> sm(NH1 + 2, 0.f);
    for (int i = nfa; i <= nfb; ++i) {
        const double t = i - i0;
        const double b = std::pow(10.0, (a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4]))) + 0.65) / 10);
        if (b <= 0) return {};
        sm[i] = float(savsm[i] / b);
    }
    const float off = -1.5f * 12000.f / NSPS;
    for (int i = nfa + 1; i <= nfb - 1; ++i) {
        if (sm[i] >= sm[i - 1] && sm[i] >= sm[i + 1] && sm[i] >= 1.18f) {
            const float den = sm[i - 1] - 2 * sm[i] + sm[i + 1];
            const float del = den != 0 ? 0.5f * (sm[i - 1] - sm[i + 1]) / den : 0.f;
            const float fp = (i + del) * kDf1 + off;
            if (fp < 200 || fp > 4910) continue;
            c.push_back({fp, sm[i] - 0.25f * (sm[i - 1] - sm[i + 1]) * del});
            if (c.size() >= 200) break;
        }
    }
    std::stable_partition(c.begin(), c.end(), [&](const Cand& k) { return std::fabs(k.hz - nfqso) <= 20.f; });
    return c;
}

// ---- down-conversion and sync (ft4_downsample.f90, sync4d.f90) --------------------------------------------------------

struct Big4 {
    std::vector<cf> cx;
    explicit Big4(const float* dd) : cx(NMAX / 2 + 1) { fftr(dd, NMAX, cx.data()); }
};

void downsample4(const Big4& b, double f0, cf* c)
{
    static const std::vector<float> window = [] {
        const double df = 12000.0 / NMAX, baud = 12000.0 / NSPS;
        const int iwt = nint(0.5 * baud / df), iwf = nint(4 * baud / df), iws = nint(baud / df);
        std::vector<float> w(NDMAX, 0.f), o(NDMAX, 0.f);
        for (int i = 0; i < iwt; ++i) w[i] = float(0.5 * (1 + std::cos(M_PI * (iwt - 1 - i) / iwt)));
        for (int i = iwt; i < iwt + iwf; ++i) w[i] = 1.f;
        for (int i = 0; i < iwt; ++i) w[iwt + iwf + i] = float(0.5 * (1 + std::cos(M_PI * i / iwt)));
        for (int k = 0; k < NDMAX; ++k) o[k] = w[(k + iws) % NDMAX];
        return o;
    }();
    const double df = 12000.0 / NMAX;
    const int i0 = nint(f0 / df);
    std::fill(c, c + NDMAX, cf(0, 0));
    if (i0 >= 0 && i0 <= NMAX / 2) c[0] = b.cx[i0];
    for (int i = 1; i <= NDMAX / 2; ++i) {
        if (i0 + i >= 0 && i0 + i <= NMAX / 2) c[i] = b.cx[i0 + i];
        if (i0 - i >= 0 && i0 - i <= NMAX / 2) c[NDMAX - i] = b.cx[i0 - i];
    }
    for (int i = 0; i < NDMAX; ++i) c[i] *= window[i] / float(NDMAX);
    fftc(c, NDMAX, false);
}

const std::array<std::array<cf, 64>, 4>& csync4()
{
    static const auto c = [] {
        std::array<std::array<cf, 64>, 4> a{};
        for (int s = 0; s < 4; ++s) {
            double ph = 0;
            int k = 0;
            for (int i = 0; i < 4; ++i) {
                const double dph = 2 * 2 * M_PI * icos4[s][i] / NSS;
                for (int j = 0; j < NSS / 2; ++j) {
                    a[s][k++] = cf(float(std::cos(ph)), float(std::sin(ph)));
                    ph = std::fmod(ph + dph, 2 * M_PI);
                }
            }
        }
        return a;
    }();
    return c;
}

float sync4d(const cf* cd, int i0, const cf* twk)
{
    const float fac = 1.f / (2 * NSS);
    float sync = 0;
    for (int s = 0; s < 4; ++s) {
        std::array<cf, 64> c = csync4()[s];
        for (int j = 0; j < 64; ++j) c[j] *= twk[j];
        const int i1 = i0 + 33 * NSS * s;
        cf z(0, 0);
        if (i1 >= 0 && i1 + 4 * NSS - 1 <= NDMAX - 1) {
            for (int m = 0; m < 64; ++m) z += cd[i1 + 2 * m] * std::conj(c[m]);
        } else if (s == 0 && i1 < 0) {
            const int npts = (i1 + 4 * NSS - 1) / 2;
            if (npts > 16)
                for (int m = 0; m <= npts; ++m) z += cd[2 * m] * std::conj(c[64 - 1 - npts + m]);
        } else if (s == 3 && i1 + 4 * NSS - 1 > NDMAX - 1) {
            const int npts = (NDMAX - 1 - i1 + 1) / 2;
            if (npts > 16)
                for (int m = 0; m < npts; ++m) z += cd[i1 + 2 * m] * std::conj(c[m]);
        }
        sync += std::abs(z * fac);
    }
    return sync;
}

const std::vector<std::array<cf, 64>>& tweaks()
{
    static const auto t = [] {
        std::vector<std::array<cf, 64>> v(33);
        for (int idf = -16; idf <= 16; ++idf)
            for (int i = 0; i < 64; ++i) {
                const double ph = 2 * M_PI * idf * (i + 1) / (FS2 / 2);
                v[idf + 16][i] = cf(float(std::cos(ph)), float(std::sin(ph)));
            }
        return v;
    }();
    return t;
}

// ---- bit metrics (get_ft4_bitmetrics.f90, with WS 3.2.1's columns 4 and 5) -------------------------------------------

using Bm = std::array<std::array<float, 2 * NN>, 5>;

bool bitmetrics(const cf* cd, int imetric, Bm& bm)
{
    std::array<std::array<cf, 4>, NN> cs;
    std::array<cf, NSS> sym;
    for (int k = 0; k < NN; ++k) {
        std::copy(cd + k * NSS, cd + k * NSS + NSS, sym.begin());
        fftc(sym.data(), NSS, true);
        for (int t = 0; t < 4; ++t) cs[k][t] = sym[t];
    }
    int nsync = 0;
    for (int a = 0; a < 4; ++a)
        for (int k = 0; k < 4; ++k) {
            const auto& v = cs[k + 33 * a];
            int b = 0;
            for (int t = 1; t < 4; ++t)
                if (std::abs(v[t]) > std::abs(v[b])) b = t;
            if (b == icos4[a][k]) ++nsync;
        }
    if (nsync < 8) return false;
    for (auto& c : bm) c.fill(0.f);
    std::array<float, 256> s2;
    for (int nseq = 1; nseq <= 3; ++nseq) {
        const int nsym = nseq == 3 ? 4 : nseq, nt = 1 << (2 * nsym), ibmax = nsym == 1 ? 1 : nsym == 2 ? 3 : 7;
        for (int ks = 0; ks + nsym <= NN; ks += nsym) {
            for (int i = 0; i < nt; ++i) {
                const int i1 = i / 64, i2 = (i & 63) / 16, i3 = (i & 15) / 4, i4 = i & 3;
                float v;
                if (nsym == 1) v = std::abs(cs[ks][gray4[i4]]);
                else if (nsym == 2) v = std::abs(cs[ks][gray4[i3]] + cs[ks + 1][gray4[i4]]);
                else v = std::abs(cs[ks][gray4[i1]] + cs[ks + 1][gray4[i2]] + cs[ks + 2][gray4[i3]] + cs[ks + 3][gray4[i4]]);
                s2[i] = imetric == 2 ? v * v : v;
            }
            const int ipt = ks * 2;
            for (int ib = 0; ib <= ibmax; ++ib) {
                float m1 = -1e30f, m0 = -1e30f;
                for (int i = 0; i < nt; ++i) {
                    if ((i >> (ibmax - ib)) & 1) m1 = std::max(m1, s2[i]);
                    else m0 = std::max(m0, s2[i]);
                }
                if (ipt + ib >= 2 * NN) continue;
                bm[nseq - 1][ipt + ib] = m1 - m0;
                if (nseq == 1) {
                    const float den = std::max(m1, m0);
                    bm[3][ipt + ib] = den > 0 ? (m1 - m0) / den : 0.f;
                }
            }
        }
    }
    bm[1][204] = bm[0][204]; bm[1][205] = bm[0][205];
    for (int i = 200; i < 204; ++i) bm[2][i] = bm[1][i];
    bm[2][204] = bm[0][204]; bm[2][205] = bm[0][205];
    for (int i = 0; i < 2 * NN; ++i) {
        float v = bm[0][i];
        if (std::fabs(bm[1][i]) > std::fabs(v)) v = bm[1][i];
        if (std::fabs(bm[2][i]) > std::fabs(v)) v = bm[2][i];
        bm[4][i] = v;
    }
    for (auto& c : bm) {
        double s = 0, s2s = 0;
        for (float v : c) { s += v; s2s += double(v) * v; }
        const double av = s / c.size(), var = s2s / c.size() - av * av;
        const float sig = float(var > 0 ? std::sqrt(var) : std::sqrt(s2s / c.size()));
        if (sig > 0)
            for (float& v : c) v /= sig;
    }
    return true;
}

Llr llrOf(const std::array<float, 2 * NN>& b)
{
    Llr l;
    for (int i = 0; i < 58; ++i) {
        l[i] = 2.83f * b[8 + i];
        l[58 + i] = 2.83f * b[74 + i];
        l[116 + i] = 2.83f * b[140 + i];
    }
    return l;
}

std::array<int, NN> tones4(const uint8_t* message77)
{
    const auto t = AetherSDR::ft4Tones(std::vector<int>(message77, message77 + 77));
    std::array<int, NN> o{};
    for (int i = 0; i < NN && i < int(t.size()); ++i) o[i] = t[i];
    return o;
}

Bits174 encodeScrambled(const uint8_t* message77)
{
    uint8_t s[77];
    for (int i = 0; i < 77; ++i) s[i] = message77[i] ^ rvec[i];
    return encode(s);
}

// ---- fit and subtraction --------------------------------------------------------------------------------------------

void fit4(const cf* cb, const std::array<int, NN>& tone, int ibest, double f1, double& tstart, double& f0)
{
    constexpr int NF = 8192, BL = 667;
    const std::vector<cf> full = gfsk(tone.data(), NN, NSPS, 1.0, 0.0, true);
    std::vector<cf> R(NF, cf(0, 0));
    for (size_t i = 0; i * 18 < full.size(); ++i) R[i] = full[i * 18];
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
        const double w = -2 * M_PI * df / FS2;
        const cf step(float(std::cos(w)), float(std::sin(w)));
        cf rot(1, 0);
        for (int t = 0; t < NDMAX; ++t) {
            z += cb[t] * std::conj(rs[t]) * rot;
            rot *= step;
            if ((t + 1) % BL == 0) { s += std::norm(z); z = cf(0, 0); }
            if ((t & 255) == 255) rot /= std::abs(rot);
        }
        return s + std::norm(z);
    };
    double tau = ibest - NSS, df = 0;
    auto line = [&](double& v, double step, int n, bool isTau) {
        double bv = v, bs = -1;
        for (int i = -n; i <= n; ++i) {
            const double x = v + i * step, sc = isTau ? score(x, df) : score(tau, x);
            if (sc > bs) { bs = sc; bv = x; }
        }
        const double a = isTau ? score(bv - step, df) : score(tau, bv - step);
        const double c = isTau ? score(bv + step, df) : score(tau, bv + step);
        const double den = a - 2 * bs + c;
        v = bv + (den < 0 ? std::clamp(0.5 * step * (a - c) / den, -step, step) : 0.0);
    };
    line(tau, 0.25, 6, true);
    line(df, 0.25, 6, false);
    line(tau, 0.05, 3, true);
    line(df, 0.05, 3, false);
    tstart = (tau + NSS) / FS2;
    f0 = std::lround(f1 / (12000.0 / NMAX)) * (12000.0 / NMAX) + df;
}

struct Filter4 {
    int nfilt;
    std::vector<cf> w;
    std::vector<float> endc;
    explicit Filter4(int n) : nfilt(n), w(NMAX, cf(0, 0)), endc(n / 2 + 1)
    {
        std::vector<double> win(n + 1);
        double sum = 0;
        for (int j = -n / 2; j <= n / 2; ++j) sum += win[j + n / 2] = std::pow(std::cos(M_PI * j / n), 2);
        for (int j = -n / 2; j <= n / 2; ++j) w[(j + NMAX) % NMAX] = cf(float(win[j + n / 2] / sum), 0);
        fftc(w.data(), NMAX, true);
        for (auto& v : w) v /= float(NMAX);
        for (int i = 0; i <= n / 2; ++i) {
            double s = 0;
            for (int m = i; m <= n / 2; ++m) s += win[m + n / 2];
            endc[i] = float(1.0 / (1.0 - s / sum));
        }
    }
};

struct Model4 {
    int nstart = 0;
    std::vector<float> y;
};

double subtract4(float* dd, const std::array<int, NN>& tone, double f0, int nstart, int nfilt, Model4* model)
{
    static const Filter4 f1400(1400), f700(700);
    const Filter4& f = nfilt <= 700 ? f700 : f1400;
    const std::vector<cf> ref = gfsk(tone.data(), NN, NSPS, 1.0, f0, true);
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
    if (model) { model->nstart = nstart; model->y.assign(NFRAME, 0.f); }
    double p = 0;
    int n = 0;
    for (int i = 0; i < NFRAME; ++i) {
        const int j = nstart + i;
        if (j < 0 || j >= NMAX) continue;
        const float y = 2.f * (c[i] * ref[i]).real();
        dd[j] -= y;
        if (model) model->y[i] = y;
        if (i >= NSPS && i < NFRAME - NSPS) { p += std::norm(c[i]); ++n; }
    }
    return n ? 2 * p / n : 0;
}

// ---- one candidate (ft4_decode.f90) ---------------------------------------------------------------------------------

struct Ap4 {
    bool haveMy = false, haveDx = false;
    std::array<int8_t, 77> bits{};   // +-1, the scrambled "MYCALL DXCALL RR73"
};

Ap4 apset4(const Station& st)
{
    Ap4 a;
    if (st.myCall.size() < 3) return a;
    const bool noDx = st.hisCall.size() < 3;
    const std::string msg = st.myCall + " " + (noDx ? st.myCall : st.hisCall) + " RR73";
    const auto r = AetherSDR::ft8Pack77(msg);
    if (!(r.ok && r.i3 == 1 && r.echo == msg)) return a;
    for (int i = 0; i < 77; ++i) a.bits[i] = int8_t(2 * (r.bits[i] ^ rvec[i]) - 1);
    a.haveMy = true;
    a.haveDx = !noDx;
    return a;
}

constexpr int8_t kCq[29] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0};
constexpr int kApPasses4[6] = {2, 2, 2, 2, 2, 3};
constexpr int kApTypes4[6][3] = {{1, 2, 0}, {2, 3, 0}, {2, 3, 0}, {3, 6, 0}, {3, 6, 0}, {3, 1, 2}};

struct Try4 {
    bool ok = false;
    std::array<uint8_t, 77> msg{};
    std::array<int, NN> tone{};
    double tstart = 0, f0 = 0;
    int ap = 0, hard = 0;
    float dmin = 0;
};

// The candidate's start and frequency (three windows of start times, coarse then fine), then its symbols.
bool frontEnd4(const Big4& big, double fc, int ibLo, int ibHi, int idfMax, std::vector<cf>& cb, int& ibest, double& f1,
               float* smaxOut)
{
    std::vector<cf> cd2(NDMAX);
    downsample4(big, fc, cd2.data());
    double s2 = 0;
    for (auto& v : cd2) s2 += std::norm(v);
    s2 /= double(NMAX) / 18;
    if (s2 > 0)
        for (auto& v : cd2) v /= float(std::sqrt(s2));
    float smax = -99;
    int ib = -1, idfb = 0;
    for (int stage = 0; stage < 2; ++stage) {
        const int dlo = stage ? idfb - 4 : -idfMax, dhi = stage ? idfb + 4 : idfMax, dst = stage ? 1 : 3;
        const int blo = stage ? ib - 5 : ibLo, bhi = stage ? ib + 5 : ibHi, bst = stage ? 1 : 4;
        smax = -99;
        int nb = -1, nd = 0;
        for (int idf = std::max(dlo, -16); idf <= std::min(dhi, 16); idf += dst)
            for (int s = blo; s <= bhi; s += bst) {
                const float v = sync4d(cd2.data(), s, tweaks()[idf + 16].data());
                if (v > smax) { smax = v; nb = s; nd = idf; }
            }
        ib = nb;
        idfb = nd;
    }
    if (smaxOut) *smaxOut = smax;
    ibest = ib;
    f1 = fc + idfb;
    if (f1 <= 10 || f1 >= 4990) return false;
    cb.assign(NDMAX, cf(0, 0));
    downsample4(big, f1, cb.data());
    double t = 0;
    for (auto& v : cb) t += std::norm(v);
    t /= double(NSS) * NN;
    if (t > 0)
        for (auto& v : cb) v /= float(std::sqrt(t));
    return true;
}

void cut(const std::vector<cf>& cb, int ibest, std::vector<cf>& cd)
{
    cd.assign(NN * NSS, cf(0, 0));
    for (int i = 0; i < NN * NSS; ++i) {
        const int j = ibest + i;
        if (j >= 0 && j < NDMAX) cd[i] = cb[j];
    }
}

Try4 try4(const Big4& big, const Cand& c, int imetric, const Ft8Options& opt, const Station& st, const Ap4& ap)
{
    Try4 r;
    static const int segs[3][2] = {{108, 560}, {560, 1266}, {-344, 108}};
    float smax1 = 0;
    for (int iseg = 0; iseg < 3; ++iseg) {
        std::vector<cf> cb, cd;
        int ibest;
        double f1;
        float smax;
        const bool ok = frontEnd4(big, c.hz, segs[iseg][0], segs[iseg][1], 12, cb, ibest, f1, &smax);
        if (iseg == 0) smax1 = smax;
        if (smax < 1.2f) continue;
        if (iseg > 0 && smax < smax1) continue;
        if (!ok) continue;
        cut(cb, ibest, cd);
        Bm bm;
        if (!bitmetrics(cd.data(), imetric, bm)) continue;
        static const uint8_t syncBits[4][8] = {{0, 0, 0, 1, 1, 0, 1, 1}, {0, 1, 0, 0, 1, 1, 1, 0}, {1, 1, 1, 0, 0, 1, 0, 0}, {1, 0, 1, 1, 0, 0, 0, 1}};
        static const int syncAt[4] = {0, 66, 132, 198};
        int q = 0;
        for (int a = 0; a < 4; ++a)
            for (int k = 0; k < 8; ++k) q += (bm[0][syncAt[a] + k] >= 0) == (syncBits[a][k] == 1);
        if (q < 20) continue;
        std::vector<Llr> base;
        for (int k = 0; k < 5; ++k) base.push_back(llrOf(bm[k]));
        const int prog = std::clamp(st.progress, 0, 5);
        struct P { int set, type; };
        std::vector<P> passes = {{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}};
        if (opt.ap && opt.depth > 1)
            for (int k = 0; k < (opt.apCqOnly ? 1 : kApPasses4[prog]); ++k) passes.push_back({2, opt.apCqOnly ? 1 : kApTypes4[prog][k]});
        float apmag = 0;
        for (float v : base[0]) apmag = std::max(apmag, std::fabs(v));
        apmag *= 1.1f;
        for (const P& p : passes) {
            Llr llr = base[p.set];
            std::array<uint8_t, 174> mask{};
            if (p.type) {
                if (p.type >= 3 && std::fabs(f1 - st.rxHz) > 50) continue;
                if (p.type >= 2 && !ap.haveMy) continue;
                if (p.type >= 3 && !ap.haveDx) continue;
                auto set = [&](int i, int s) { mask[i] = 1; llr[i] = apmag * s; };
                if (p.type == 1)
                    for (int i = 0; i < 29; ++i) set(i, 2 * (kCq[i] ^ rvec[i]) - 1);
                if (p.type == 2)
                    for (int i = 0; i < 29; ++i) set(i, ap.bits[i]);
                if (p.type == 3)
                    for (int i = 0; i < 58; ++i) set(i, ap.bits[i]);
                if (p.type == 6)
                    for (int i = 0; i < 77; ++i) set(i, ap.bits[i]);
            }
            DecodeOptions o;
            o.maxOsd = opt.depth < 3 ? -1 : std::fabs(f1 - st.rxHz) <= 50 ? 3 : 2;
            o.osdDepth = 2;
            const DecodeResult d = decode174(llr, mask.data(), o);
            if (!d.ok || d.hardErrors < 0) continue;
            bool any = false;
            for (int i = 0; i < 77; ++i) any |= d.cw[i];
            if (!any) continue;
            std::array<uint8_t, 77> m{};
            for (int i = 0; i < 77; ++i) m[i] = d.cw[i] ^ rvec[i];
            thread_local AetherSDR::Ft8HashBook scratch;
            bool uok = false;
            AetherSDR::ft8Unpack77(scratch, std::vector<int>(m.begin(), m.end()), uok);
            if (!uok) return r;   // as jt9: an unreadable message ends this candidate
            r.ok = true;
            r.msg = m;
            r.tone = tones4(m.data());
            r.ap = p.type;
            r.hard = d.hardErrors;
            r.dmin = d.dmin;
            fit4(cb.data(), r.tone, ibest, f1, r.tstart, r.f0);
            return r;
        }
    }
    return r;
}

// a7: the same hypotheses as FT8, against this candidate's metrics.
Try4 a7try4(const Big4& big, const A7Entry& e, const Ft8Options& opt)
{
    Try4 r;
    std::vector<cf> cb, cd;
    int ibest;
    double f1;
    const int ib0 = nint((e.dt + 0.5) * FS2);
    if (!frontEnd4(big, e.hz, ib0 - 8, ib0 + 8, 6, cb, ibest, f1, nullptr)) return r;
    cut(cb, ibest, cd);
    Bm bm;
    if (!bitmetrics(cd.data(), 1, bm)) return r;
    std::vector<Llr> sets;
    for (int k = 0; k < 5; ++k) sets.push_back(llrOf(bm[k]));
    float best = 1e30f, second = 1e30f;
    const A7Message* bh = nullptr;
    int bhard = 0;
    const auto msgs = a7Messages(e, opt.bothRr73);
    std::vector<Bits174> cws;
    for (const auto& m : msgs) cws.push_back(encodeScrambled(m.bits.data()));
    for (size_t h = 0; h < msgs.size(); ++h) {
        float dm = 1e30f;
        int hard = 0;
        for (const auto& l : sets) {
            float s = 0;
            int n = 0;
            for (int i = 0; i < 174; ++i)
                if ((l[i] >= 0) != (cws[h][i] == 1)) { s += std::fabs(l[i]); ++n; }
            if (s < dm) { dm = s; hard = n; }
        }
        if (dm < best) { second = best; best = dm; bh = &msgs[h]; bhard = hard; }
        else if (dm < second) second = dm;
    }
    if (!bh || best > 100.f || second / std::max(best, 1e-6f) < 1.3f) return r;
    if (bh->text.compare(0, 6, "QU1RK ") == 0 || (bh->text.compare(0, 3, "CQ ") == 0 && e.grid.empty())) return r;
    r.ok = true;
    r.msg = bh->bits;
    r.tone = tones4(r.msg.data());
    r.ap = 7;
    r.hard = bhard;
    r.dmin = best;
    fit4(cb.data(), r.tone, ibest, f1, r.tstart, r.f0);
    return r;
}

}  // namespace

struct Ft4Decoder::Impl {
    AetherSDR::Ft8HashBook book;
    std::vector<A7Entry> a7[2];
    long a7Slot[2] = {-100, -100};
    std::vector<std::string> texts[2];
};

Ft4Decoder::Ft4Decoder() : d(new Impl) {}
Ft4Decoder::~Ft4Decoder() = default;

std::vector<Ft8Decode> Ft4Decoder::decode(const float* audio, long slot, const Ft8Options& opt, const Station& st)
{
    std::vector<float> dd(audio, audio + NMAX);
    const int seq = int(((slot % 2) + 2) % 2);
    std::vector<A7Entry> prev = d->a7Slot[seq] == slot - 2 ? d->a7[seq] : std::vector<A7Entry>{};
    std::vector<A7Entry> now;
    auto remember = [&](const std::string& m, float dt, float hz) {
        A7Entry e;
        if (!a7Entry(m, dt, hz, e)) return;
        for (auto& p : prev)
            if (std::fabs(p.hz - hz) <= 6.f && p.c2 == e.c2) p.used = true;
        now.push_back(e);
    };
    const Ap4 ap = apset4(st);
    const int threads = opt.threads > 0 ? opt.threads : std::max(1u, std::thread::hardware_concurrency());
    std::vector<Ft8Decode> out;
    struct Sig { std::array<int, NN> tone; double f0; int nstart; double snr; Model4 model; };
    std::vector<Sig> sigs;
    Spec4 sp;
    auto take = [&](const Try4& t) {
        Sig g{t.tone, t.f0, nint(t.tstart * 12000) - NSPS, 0, {}};
        const double p = subtract4(dd.data(), t.tone, t.f0, g.nstart, 1400, opt.refine ? &g.model : nullptr);
        const int bin = std::clamp(nint((t.f0 + 31) / kDf1), 1, NH1);
        g.snr = 10 * std::log10(std::max(p, 1e-12) / (std::max(sp.noise[bin], 1e-12f) * 2500.0 / 6000.0));
        sigs.push_back(std::move(g));
        return sigs.back().snr;
    };
    auto known = [&](const std::string& m) {
        return std::any_of(out.begin(), out.end(), [&](const Ft8Decode& x) { return x.message == m; });
    };
    auto report = [&](const Try4& t, int passNo) {
        const double snr = take(t);
        bool ok = false;
        const std::string m = AetherSDR::ft8Unpack77(d->book, std::vector<int>(t.msg.begin(), t.msg.end()), ok);
        if (!ok || known(m)) return 0;
        if (opt.weakCheck && snr < opt.weakBelow && !plausibleWeak(m, t.msg.data(), opt.contest, opt.hound)) return 0;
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
    auto pass = [&](int imetric, int passNo) {
        const std::vector<Cand> cands = candidates4(dd.data(), opt.lowHz, opt.highHz, st.rxHz, sp);
        const Big4 big(dd.data());
        std::vector<Try4> tries(cands.size());
        parallel(int(cands.size()), threads, [&](int i) { tries[i] = try4(big, cands[i], imetric, opt, st, ap); });
        int fresh = 0;
        for (const Try4& t : tries)
            if (t.ok) fresh += report(t, passNo);
        return fresh;
    };
    auto a7 = [&]() {
        if (!opt.ap || !opt.a7 || prev.empty() || opt.depth < 2) return 0;
        const Big4 big(dd.data());
        std::vector<Try4> tries(prev.size());
        parallel(int(prev.size()), threads, [&](int i) {
            if (!prev[i].used) tries[i] = a7try4(big, prev[i], opt);
        });
        int fresh = 0;
        for (size_t i = 0; i < tries.size(); ++i)
            if (tries[i].ok) { fresh += report(tries[i], 70); prev[i].used = true; }
        return fresh;
    };
    auto refine = [&]() {
        std::vector<int> order(sigs.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return sigs[x].snr > sigs[y].snr; });
        for (int i : order) {
            Sig& g = sigs[i];
            for (int k = 0; k < int(g.model.y.size()); ++k) {
                const int j = g.model.nstart + k;
                if (j >= 0 && j < NMAX) dd[j] += g.model.y[k];
            }
            subtract4(dd.data(), g.tone, g.f0, g.nstart, 1400, &g.model);
        }
    };
    const int nsp = opt.depth == 1 ? 1 : 3;
    int before = 0;
    for (int isp = 1; isp <= nsp; ++isp) {
        if (isp == 2 && out.empty()) break;
        if (isp == 3 && int(out.size()) == before) break;
        before = int(out.size());
        pass(isp <= 2 ? 1 : 2, isp);
    }
    a7();
    for (int k = 0; opt.refine && opt.depth >= 2 && k < opt.extraPasses; ++k) {
        refine();
        if (pass(2, 4 + k) + a7() == 0) break;
    }
    d->a7[seq] = now;
    d->a7Slot[seq] = slot;
    return out;
}

}  // namespace dec
