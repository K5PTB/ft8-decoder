// log(e^a + e^b) and tanh from small tables: the C library's log1p, exp and tanh took a third of the decoding time on a
// Mac and more on Windows, and differ in the last digit from one system to the next.
#pragma once
#include <array>
#include <cmath>
#include <complex>

namespace dec {

// Linear interpolation in steps of 1/64 over 0 <= x < 16, `beyond` above: errors below 1e-5 (softplus) and 3e-5 (tanh).
struct SmallTable {
    static constexpr int kPerUnit = 64, kSize = 16 * kPerUnit;
    std::array<float, kSize + 1> v{}, d{};
    float beyond = 0;
    template <class F> SmallTable(F f, float past) : beyond(past)
    {
        for (int i = 0; i <= kSize; ++i) v[i] = float(f(double(i) / kPerUnit));
        for (int i = 0; i < kSize; ++i) d[i] = v[i + 1] - v[i];
    }
    float operator()(float x) const
    {
        const float p = x * kPerUnit;
        if (!(p < float(kSize))) return beyond;
        const int i = int(p);
        return v[i] + (p - float(i)) * d[i];
    }
};

inline const SmallTable kSoftplus([](double x) { return std::log1p(std::exp(-x)); }, 0.f);
inline const SmallTable kTanh([](double x) { return std::tanh(x); }, 1.f);

template <class T> inline T logAddExp(T a, T b) { return a > b ? a + T(kSoftplus(float(a - b))) : b + T(kSoftplus(float(b - a))); }
inline float fastTanh(float x) { return x < 0 ? -kTanh(-x) : kTanh(x); }

// |z|, without the library's care for overflow: no value here comes near it.
template <class T> inline T mag(const std::complex<T>& z) { return std::sqrt(z.real() * z.real() + z.imag() * z.imag()); }

}  // namespace dec
