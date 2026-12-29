// Unit tests: python3 -c '' not needed; build and run ./unit_tests. Exits non-zero on the first failure.
#include "Ft4Encode.h"
#include "Ft8Pack77.h"
#include "dsp.h"
#include "ldpc.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

#define CHECK(c) do { if (!(c)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #c); std::exit(1); } } while (0)

int main()
{
    std::mt19937 rng(7);
    // 1. The encoder and CRC agree with the encoder proved against WSJT-X's ft8code/ft4code.
    for (int t = 0; t < 2000; ++t) {
        std::vector<int> b(77);
        uint8_t u[77];
        for (int i = 0; i < 77; ++i) u[i] = uint8_t(b[i] = rng() & 1);
        const auto ref = AetherSDR::ft4Codeword(b);
        const auto cw = dec::encode(u);
        for (int i = 0; i < 174; ++i) CHECK(int(cw[i]) == ref[i]);
        CHECK(dec::crcOk(cw.data()));
        uint8_t bad[91];
        for (int i = 0; i < 91; ++i) bad[i] = cw[i];
        bad[rng() % 91] ^= 1;
        CHECK(!dec::crcOk(bad));
    }
    std::printf("encoder and CRC: ok\n");

    // 2. Belief propagation and OSD find codewords in noise; OSD finds one BP cannot.
    std::normal_distribution<float> g(0, 1);
    // Es/N0 per coded bit: sigma 0.6 -> +1.4 dB, 0.75 -> -0.5 dB, 0.9 -> -2.1 dB
    for (float sigma : {0.6f, 0.75f, 0.9f}) {
        int bp = 0, osd = 0, wrong = 0;
        for (int t = 0; t < 400; ++t) {
            uint8_t u[77];
            for (int i = 0; i < 77; ++i) u[i] = rng() & 1;
            const auto cw = dec::encode(u);
            dec::Llr llr;
            for (int i = 0; i < 174; ++i) llr[i] = 2 * ((2 * cw[i] - 1) + sigma * g(rng)) / (sigma * sigma);
            dec::DecodeOptions o;
            const auto r = dec::decode174(llr, nullptr, o);
            if (!r.ok) continue;
            if (r.cw != cw) { ++wrong; continue; }
            (r.how == 1 ? bp : osd)++;
        }
        std::printf("decoder, sigma %.2f: %d by BP, %d by OSD, %d wrong of 400\n", sigma, bp, osd, wrong);
        CHECK(wrong == 0);
        if (sigma < 0.7f) CHECK(bp + osd >= 396);
        if (sigma > 0.8f) CHECK(osd > 0);
    }

    // 3. OSD alone corrects a few strong errors among the least reliable bits.
    for (int t = 0; t < 50; ++t) {
        uint8_t u[77];
        for (int i = 0; i < 77; ++i) u[i] = rng() & 1;
        const auto cw = dec::encode(u);
        dec::Llr llr;
        for (int i = 0; i < 174; ++i) llr[i] = (2 * cw[i] - 1) * (2.f + (rng() % 100) / 25.f);
        for (int k = 0; k < 2; ++k) { const int i = rng() % 174; llr[i] = -llr[i] * 0.3f; }
        const auto r = dec::osd174(llr, nullptr, 2);
        CHECK(r.ok && r.cw == cw);
    }
    std::printf("OSD: ok\n");

    // 4. Unpacking with a persistent book resolves a hashed call it has seen.
    AetherSDR::Ft8HashBook book;
    auto p = AetherSDR::ft8Pack77("<PJ4/K1ABC> W9XYZ RR73");
    bool ok = false;
    std::string m = AetherSDR::ft8Unpack77(book, p.bits, ok);
    CHECK(ok);
    AetherSDR::ft8RememberCall(book, "PJ4/K1ABC");
    m = AetherSDR::ft8Unpack77(book, p.bits, ok);
    std::printf("hashed call: %s\n", m.c_str());
    CHECK(ok && m.find("PJ4/K1ABC") != std::string::npos);

    // 5. The waveform has unit amplitude in the middle and the right length.
    const int tones[79] = {3, 1, 4, 0, 6, 5, 2};
    const auto w = dec::gfsk(tones, 79, 1920, 2.0, 1500, false);
    CHECK(w.size() == 79 * 1920 && std::fabs(std::abs(w[70000]) - 1) < 1e-4);
    std::printf("all unit tests passed\n");
    return 0;
}
