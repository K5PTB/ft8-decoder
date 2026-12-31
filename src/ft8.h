// FT8 receive: one 15 s slot of 12 kHz audio in, decoded messages out.
//
// The first stage follows WSJT-X 3.0.2's single-threaded FT8 decoder (lib/ft8_decode.f90, ft8/sync8.f90, ft8b.f90,
// ft8_downsample.f90, sync8d.f90, subtractft8.f90; GPL-3.0, Copyright (C) 2001-2026 by Joseph Taylor, K1JT, and
// other members of the WSJT Development Group); the code is new. What goes beyond it is switched by Ft8Options.
#pragma once
#include "ldpc.h"

#include <array>
#include <atomic>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace dec {

struct Station {
    std::string myCall, myGrid, hisCall, hisGrid;
    int progress = 0;      // WSJT-X's QSO progress, 0 to 5
    int rxHz = 1500, txHz = 1500;
};

struct Ft8Options {
    int depth = 3;
    int lowHz = 200, highHz = 3000;
    bool ap = true;
    bool apCqOnly = false;
    int apWidthHz = 75;
    int threads = 0;       // 0: as many as the machine has
    // Beyond WSJT-X 3.0.2:
    bool bothRr73 = true;  // a priori decoding tries RR73 as WSJT-X 3.0 sends it and as 3.3 does
    bool a7 = true;        // WSJT-X's a7: the next message of a station decoded 30 s ago
    bool a8 = true;        // WSJT-X's a8: the DX station's possible messages at the Rx frequency (needs DX call and grid)
    bool refine = true;    // after the passes: each signal subtracted again without its neighbors, then more passes
    int extraPasses = 4;
    double fastAbove = 99; // SNR above which the refit follows the amplitude faster
    int fastFilter = 2000;
    bool likelihoods = true; // two more LLR sets: noncoherent likelihoods with the signal's own level
    int fineSync = 1;      // last sync step with each Costas array coherent: 0 off, 1 on, 2 on and without it if that fails
    int weighted = 1;      // two more LLR sets, weighted by symbol and tone noise: 0 off, 1 in the later passes, 2 in all
    bool iterative = true; // a last pass: demodulation and decoding in turns (see iterativeDecode)
    bool combine = true;   // an undecoded signal is added to the same station's next transmission
    bool deep = false;     // a last pass: ordered statistics with triple flips for well-synced candidates
    int deepSync = 9;
    int deepMaxHard = 36;
    bool earlyPass = true; // first a pass on the first 11.8 s, as jt9 does at its early stage
    bool latePass = true;  // a pass without the first 3.5 s
    bool carriers = true;  // steady carriers are taken out before decoding
    int apCheck = 1;       // a decode that assumes my call must be supported by the audio: 0 off, 1 all, 2 only type 2 (see supportOf)
    bool dxTrack = true;   // AP for the DX station's messages to others: any, 73, RR73 (near the Rx frequency)
    bool secondStart = true; // sync candidates: also the next best start time on each frequency
    bool weakCheck = true; // weak decodes must be plausible messages (see plausibleWeak)
    double weakBelow = -18;
    bool contest = false;  // the operator takes part in a contest: its exchanges are expected
    bool hound = false;
};

struct Ft8Decode {
    std::string message;
    int snr = 0;           // dB in 2500 Hz
    float dt = 0;          // s, against 0.5 s into the slot
    float hz = 0;
    int ap = 0;            // WSJT-X's a-priori type, 0 for none
    int hardErrors = 0;
    float dmin = 0;
    int pass = 0;
};

class Ft8Decoder {
public:
    Ft8Decoder();
    ~Ft8Decoder();
    // audio: 180000 samples (15 s). slot: its number since some epoch (the parity tells even from odd).
    // stop > 0: an early stage on the first `stop` samples (jt9's 41 and 47), which a set `cancel` cuts short between
    // passes; it changes nothing the slot's final decode reads but the hash table of calls.
    // sofar: the final decode hands it what it has before each of its slow steps, all of it each time; the result has these
    // too, with their SNRs measured again, but for a rare one that a later decode shows to be false.
    using SoFar = std::function<void(const std::vector<Ft8Decode>&)>;
    std::vector<Ft8Decode> decode(const float* audio, long slot, const Ft8Options& opt, const Station& st, int stop = 0,
                                  const std::atomic<bool>* cancel = nullptr, const SoFar& sofar = {});

    struct Impl;
private:
    std::unique_ptr<Impl> d;
};

}  // namespace dec
