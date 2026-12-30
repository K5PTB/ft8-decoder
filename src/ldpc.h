// The (174,91) LDPC code with CRC-14 that FT8 and FT4 share: encoder, belief propagation and ordered-statistics
// decoding. The algorithms follow WSJT-X 3.0.2's lib/ft8/decode174_91.f90 and osd174_91.f90 (GPL-3.0, Copyright (C)
// 2001-2026 by Joseph Taylor, K1JT, and other members of the WSJT Development Group); the code here is new.
//
// Bit order is WSJT-X's: 77 message bits, 14 CRC bits, 83 parity bits. A log-likelihood ratio is positive for a 1.
#pragma once
#include <array>
#include <cstdint>
#include <vector>

namespace dec {

constexpr int kN = 174, kK = 91, kM = 83;
using Bits174 = std::array<uint8_t, kN>;
using Llr = std::array<float, kN>;

// CRC-14 over 77 message bits, as WSJT-X computes it (5 zero bits appended, polynomial 0x6757). 14 bits, MSB first.
uint16_t crc14(const uint8_t* msg77);
bool crcOk(const uint8_t* cw91);
// The codeword of 77 message bits.
Bits174 encode(const uint8_t* msg77);

struct DecodeResult {
    bool ok = false;
    Bits174 cw{};
    int hardErrors = -1;   // disagreements with the hard decisions of the channel LLRs
    float dmin = 0;        // their summed |LLR|
    int how = 0;           // 1 belief propagation, 2 ordered statistics
};

struct DecodeOptions {
    int maxIterations = 30;
    int maxOsd = 2;        // <0: BP only; 0: OSD once on the channel LLRs; n: OSD on the first n saved BP sums
    int osdDepth = 2;      // WSJT-X's norder
};

// WSJT-X's hybrid decoder. apmask: 1 where the bit is known a priori (BP leaves it, OSD does not flip it).
DecodeResult decode174(const Llr& llr, const uint8_t* apmask, const DecodeOptions& opt);

// Belief propagation alone, for a demodulator that takes its result back: the bits' LLRs after `iterations` (channel plus
// what the checks say). True, with cw, when it reaches a codeword whose CRC is right.
bool bpSoft(const Llr& llr, int iterations, Llr& out, Bits174& cw);

// Ordered statistics alone: the most likely codeword near the hard decisions of llr. hardErrors negative if its CRC fails.
DecodeResult osd174(const Llr& llr, const uint8_t* apmask, int depth);

}  // namespace dec
