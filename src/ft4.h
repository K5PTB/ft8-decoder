// FT4 receive: one 7.5 s slot of 12 kHz audio in (72576 samples are used), decoded messages out.
//
// The first stage follows WSJT-X 3.0.2's FT4 decoder (lib/ft4_decode.f90, ft4/getcandidates4.f90, ft4_downsample.f90,
// sync4d.f90, get_ft4_bitmetrics.f90, subtractft4.f90; GPL-3.0, Copyright (C) 2001-2026 by Joseph Taylor, K1JT, and
// other members of the WSJT Development Group), with the additions WS 3.2.1 (wsjtx-improved, Uwe Risse DG2YCB, GPL-3.0)
// showed to help: two more bit metrics, squared metrics in the last pass, later start times, a7. The code is new.
#pragma once
#include "ft8.h"

#include <memory>
#include <vector>

namespace dec {

class Ft4Decoder {
public:
    Ft4Decoder();
    ~Ft4Decoder();
    // audio: at least 72576 samples. slot: its number (7.5 s each since some epoch).
    std::vector<Ft8Decode> decode(const float* audio, long slot, const Ft8Options& opt, const Station& st);

    struct Impl;
private:
    std::unique_ptr<Impl> d;
};

}  // namespace dec
