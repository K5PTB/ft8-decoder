// Unit tests: python3 -c '' not needed; build and run ./unit_tests. Exits non-zero on the first failure.
#include "Ft4Encode.h"
#include "Ft8Pack77.h"
#include "common.h"
#include "dsp.h"
#include "ldpc.h"

#include <algorithm>
#include <array>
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

    // 4b. The operator's call and the DX call fill in hashes without having been heard (WSJT-X's mycall13, dxcall13).
    {
        struct Case { const char* sent; const char* my; const char* dx; const char* want; };
        const Case cases[] = {
            {"<K5PTB> W1AW/8OH RR73", "", "", "<...> W1AW/8OH RR73"},             // type 4, 12-bit hash: unknown
            {"<K5PTB> W1AW/8OH RR73", "K5PTB", "", "<K5PTB> W1AW/8OH RR73"},      // My Call wins its hash
            {"<K5PTB> W1AW/8OH RR73", "K5PTB", "W1AW/8OH", "<K5PTB> W1AW/8OH RR73"},
            {"<K5PTB> W1AW/8OH RR73", "N0CALL", "", "<...> W1AW/8OH RR73"},       // someone else's call: not it
            {"<K5PTB> W9XYZ -10", "K5PTB", "", "<K5PTB> W9XYZ -10"},              // type 1, 22-bit hash in call 1
            {"K1ABC RR73; W9XYZ <KH1/KH7Z> -12", "", "KH1/KH7Z", "K1ABC RR73; W9XYZ <KH1/KH7Z> -12"},   // 10-bit DX
        };
        for (const Case& c : cases) {
            AetherSDR::Ft8HashBook b;
            AetherSDR::ft8SetStation(b, c.my, c.dx);
            const auto q = AetherSDR::ft8Pack77(c.sent);
            CHECK(q.ok);
            bool k = false;
            const std::string got = AetherSDR::ft8Unpack77(b, q.bits, k);
            if (!k || got != c.want) std::printf("station hash: sent '%s', my '%s', dx '%s': got '%s', want '%s'\n",
                                                 c.sent, c.my, c.dx, got.c_str(), c.want);
            CHECK(k && got == c.want);
        }
        std::printf("station hashes: ok\n");
    }

    // 4c. a7 for a CQ: the decoys fail to pack, and like genft8 they leave the all-zero codeword to compete with.
    {
        dec::A7Entry e;
        CHECK(dec::a7Entry("CQ W6ING FM07", 0.1f, 2197.f, e));
        const auto h = dec::a7Messages(e, true);
        int zero = 0, cq = 0;
        for (const auto& x : h) {
            zero += std::all_of(x.bits.begin(), x.bits.end(), [](uint8_t b) { return b == 0; });
            cq += x.text == "CQ W6ING FM07";
        }
        std::printf("a7 for a CQ: %zu hypotheses, %d all-zero, %d the CQ\n", h.size(), zero, cq);
        CHECK(h.size() >= 2 && zero == 1 && cq == 1);
    }

    // 4d. An EU VHF contest message with neither call known names nobody: rejected off that contest.
    {
        const auto q = AetherSDR::ft8Pack77("<PA3XYZ> <G4ABC/P> R 590003 IO91NP");
        CHECK(q.ok && q.i3 == 5);
        std::array<uint8_t, 77> b{};
        for (int i = 0; i < 77; ++i) b[i] = uint8_t(q.bits[i]);
        AetherSDR::Ft8HashBook fresh, knows;
        AetherSDR::ft8RememberCall(knows, "PA3XYZ");
        bool k1 = false, k2 = false;
        const std::string none = AetherSDR::ft8Unpack77(fresh, q.bits, k1), one = AetherSDR::ft8Unpack77(knows, q.bits, k2);
        std::printf("EU VHF: '%s' / '%s'\n", none.c_str(), one.c_str());
        CHECK(k1 && k2 && dec::noCallKnown(none, b.data()) && !dec::noCallKnown(one, b.data()));
    }

    // 4e. The R-grid form, from the bits: only CALL CALL R GRID, not reports, R reports, RRR, RR73 or 73.
    for (const char* m : {"K5PTB BM4FKM R RQ99", "K5PTB W9XYZ EM13", "K5PTB W9XYZ R-10", "K5PTB W9XYZ RRR", "K5PTB W9XYZ RR73", "K5PTB W9XYZ 73"}) {
        const auto q = AetherSDR::ft8Pack77(m);
        std::array<uint8_t, 77> b{};
        for (int i = 0; i < 77; ++i) b[i] = uint8_t(q.bits[i]);
        const bool want = std::string(m) == "K5PTB BM4FKM R RQ99";
        if (dec::rGridBits(b.data()) != want || dec::rGrid(m) != want) std::printf("R grid wrong for '%s'\n", m);
        CHECK(q.ok && dec::rGridBits(b.data()) == want && dec::rGrid(m) == want);
    }
    std::printf("R grid: ok\n");

    // 5. The waveform has unit amplitude in the middle and the right length.
    const int tones[79] = {3, 1, 4, 0, 6, 5, 2};
    const auto w = dec::gfsk(tones, 79, 1920, 2.0, 1500, false);
    CHECK(w.size() == 79 * 1920 && std::fabs(std::abs(w[70000]) - 1) < 1e-4);
    std::printf("all unit tests passed\n");
    return 0;
}
