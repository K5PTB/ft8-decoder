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

// Subtracts a known waveform with a slowly varying complex amplitude: the audio times the conjugate reference, smoothed by a
// cos^2 window of nfilt samples (as WSJT-X's subtractft8/subtractft4), gives the amplitude; 2 Re(amplitude * reference) is
// taken from dd. The smoothing runs on 5 ms block means (12 kHz / 60), which is all a 3 Hz wide amplitude needs.
// Returns the signal's mean power over [powFrom, powTo) of the reference; model (if given) receives what was taken.
double lpfSubtract(float* dd, int nmax, const std::vector<cf>& ref, int nstart, int nfilt, std::vector<float>* model,
                   int powFrom, int powTo);

}  // namespace dec
