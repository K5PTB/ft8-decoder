#include "dsp.h"

#define POCKETFFT_NO_MULTITHREADING
#include "../third_party/pocketfft_hdronly.h"

#include <cmath>
#include <map>
#include <memory>
#include <mutex>

namespace dec {
namespace {

template <class P>
const P& plan(size_t n)
{
    static std::mutex m;
    static std::map<size_t, std::unique_ptr<P>> cache;
    std::lock_guard<std::mutex> g(m);
    auto& p = cache[n];
    if (!p) p.reset(new P(n));
    return *p;
}

}  // namespace

void fftc(cf* data, size_t n, bool forward)
{
    plan<pocketfft::detail::pocketfft_c<float>>(n).exec(reinterpret_cast<pocketfft::detail::cmplx<float>*>(data), 1.f,
                                                         forward);
}

void fftr(const float* in, size_t n, cf* out)
{
    std::vector<float> t(in, in + n);
    plan<pocketfft::detail::pocketfft_r<float>>(n).exec(t.data(), 1.f, true);
    out[0] = cf(t[0], 0);
    size_t i = 1, ii = 1;
    for (; ii + 1 < n; ++i, ii += 2) out[i] = cf(t[ii], t[ii + 1]);
    if (ii < n) out[i] = cf(t[ii], 0);
}

std::vector<cf> gfsk(const int* tones, int nsym, int nsps, double bt, double f0, bool ft4, int fs)
{
    const int n = nsps;
    static std::mutex m;
    static std::map<std::pair<int, double>, std::vector<double>> cache;   // the pulse, per symbol length and BT
    const std::vector<double>* pp;
    {
        std::lock_guard<std::mutex> g(m);
        auto& v = cache[{n, bt}];
        if (v.empty()) {
            const double k = M_PI * std::sqrt(2.0 / std::log(2.0)) * bt;
            v.resize(3 * n);
            for (int i = 0; i < 3 * n; ++i) {
                const double x = (i - 1.5 * n) / n;
                v[i] = 0.5 * (std::erf(k * (x + 0.5)) - std::erf(k * (x - 0.5)));
            }
        }
        pp = &v;
    }
    const std::vector<double>& p = *pp;
    std::vector<double> d(size_t(nsym + 2) * n, 0.0);
    for (int s = 0; s < nsym; ++s)
        for (int j = 0; j < 3 * n; ++j) d[size_t(s) * n + j] += p[j] * tones[s];
    int r;
    size_t off = 0, len = d.size();
    if (!ft4) {
        for (int j = 0; j < 2 * n; ++j) {
            d[j] += p[n + j] * tones[0];
            d[d.size() - 2 * n + j] += p[j] * tones[nsym - 1];
        }
        off = n;
        len = size_t(nsym) * n;
        r = n / 8;
    } else {
        r = n;
    }
    std::vector<cf> w(len);
    double ph = 0;
    const double two = 2 * M_PI / fs;
    for (size_t i = 0; i < len; ++i) {
        const float pf = float(ph);
        w[i] = cf(std::cos(pf), std::sin(pf));
        ph += two * (f0 + d[off + i] * fs / n);
        if (ph > 2 * M_PI) ph -= 2 * M_PI * std::floor(ph / (2 * M_PI));
    }
    for (int i = 0; i < r; ++i) {
        const float a = float(0.5 * (1 - std::cos(M_PI * i / r)));
        w[i] *= a;
        w[len - 1 - i] *= a;
    }
    return w;
}

double lpfSubtract(float* dd, int nmax, const std::vector<cf>& ref, int nstart, int nfilt, std::vector<float>* model,
                   int powFrom, int powTo)
{
    constexpr int D = 60;
    const int n = int(ref.size()), nb = (n + D - 1) / D;
    std::vector<cf> b(nb, cf(0, 0));
    std::vector<int> cnt(nb, 0);
    // the samples of the reference that lie in the audio: i in [i0, i1)
    const int i0 = std::max(0, -nstart), i1 = std::min(n, nmax - nstart);
    for (int k = i0 / D; k < nb && k * D < i1; ++k) {
        const int ia = std::max(i0, k * D), ib = std::min(i1, (k + 1) * D);
        float re = 0, im = 0;   // the sum in sample order, as b[k] += dd * conj(ref) would make it
        for (int i = ia; i < ib; ++i) {
            const float x = dd[nstart + i];
            const float pr = x * ref[i].real(), pi = x * -ref[i].imag();
            re += pr;
            im += pi;
        }
        b[k] = cf(re, im);
        cnt[k] = ib - ia;
    }
    for (int k = 0; k < nb; ++k)
        if (cnt[k]) b[k] /= float(cnt[k]);
    // the window, in blocks
    const double hw = nfilt / 2.0 / D;
    const int h = int(std::floor(hw));
    std::vector<double> win(2 * h + 1);
    for (int j = -h; j <= h; ++j) win[j + h] = std::pow(std::cos(M_PI * j / (2 * hw)), 2);
    std::vector<cf> f(nb, cf(0, 0));
    for (int k = 0; k < nb; ++k) {
        std::complex<double> a(0, 0);
        double w = 0;
        for (int j = -h; j <= h; ++j) {
            const int m = k + j;
            if (m < 0 || m >= nb || !cnt[m]) continue;
            a += std::complex<double>(b[m]) * win[j + h];
            w += win[j + h];
        }
        f[k] = w > 0 ? cf(a / w) : cf(0, 0);   // dividing by the weight inside: the end correction
    }
    if (model) model->assign(n, 0.f);
    double p = 0;
    int np = 0;
    float* mo = model ? model->data() : nullptr;
    // where each sample lies between the block centres, and its two weights: these depend only on i and n, so they
    // are made once per length (the same numbers as computing them here)
    struct Interp {
        std::vector<int> k0;
        std::vector<float> w0, w1;
    };
    static std::mutex im;
    static std::map<int, std::unique_ptr<Interp>> itab;
    const Interp* ip;
    {
        std::lock_guard<std::mutex> g(im);
        auto& e = itab[n];
        if (!e) {
            e.reset(new Interp);
            e->k0.resize(n);
            e->w0.resize(n);
            e->w1.resize(n);
            for (int i = 0; i < n; ++i) {
                const double x = (i - (D - 1) / 2.0) / D;
                int k0 = int(std::floor(x));
                double t = x - k0;
                if (k0 < 0) { k0 = 0; t = 0; }
                if (k0 >= nb - 1) { k0 = nb - 1; t = 0; }
                e->k0[i] = k0;
                e->w0[i] = float(1 - t);
                e->w1[i] = float(t);
            }
        }
        ip = e.get();
    }
    const int* K0 = ip->k0.data();
    const float *W0 = ip->w0.data(), *W1 = ip->w1.data();
    for (int i = std::max(0, -nstart); i < n && nstart + i < nmax; ++i) {
        const int j = nstart + i;
        const int k0 = K0[i];
        const cf a = k0 + 1 < nb ? f[k0] * W0[i] + f[k0 + 1] * W1[i] : f[k0];
        // the real part of a * ref[i], each product rounded on its own (as the complex multiply does: no fused op)
        const float ac = a.real() * ref[i].real();
        const float bd = a.imag() * ref[i].imag();
        const float y = 2.f * (ac - bd);
        dd[j] -= y;
        if (mo) mo[i] = y;
        if (i >= powFrom && i < powTo) { p += std::norm(a); ++np; }
    }
    return np ? 2 * p / np : 0;
}

}  // namespace dec
