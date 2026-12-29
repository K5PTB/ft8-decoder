// Signal processing shared by FT8 and FT4: FFTs (pocketfft, BSD licence) and the GFSK waveform.
#pragma once
#include <complex>
#include <cstddef>
#include <vector>

namespace dec {

using cf = std::complex<float>;
constexpr int kFs = 12000;

// Unnormalized transforms; forward is exp(-2 pi i k n / N). Plans are cached; safe from many threads.
void fftc(cf* data, size_t n, bool forward);
void fftr(const float* in, size_t n, cf* out);   // n real samples to n/2+1 bins

// The complex GFSK waveform exp(i phi(t)) of a tone sequence starting at frequency f0, as WSJT-X makes it
// (gen_ft8wave / gen_ft4wave): Gaussian-smoothed frequency pulses over three symbols, raised-cosine ramps.
// FT8: nsym*nsps samples, sample 0 at the start of the first symbol. FT4: (nsym+2)*nsps, with a ramp symbol each end.
std::vector<cf> gfsk(const int* tones, int nsym, int nsps, double bt, double f0, bool ft4, int fs = kFs);

}  // namespace dec
