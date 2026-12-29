// Helpers shared by FT8 and FT4: threads, message plausibility, the a7 table. Derived from WSJT-X (GPL-3.0); WSJT-X and its
// modes are Copyright (C) 2001-2026 by Joseph Taylor, K1JT, and other members of the WSJT Development Group.
#pragma once
#include "Ft8Pack77.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>

namespace dec {

template <class F>
inline void parallel(int n, int threads, F&& fn)
{
    if (threads <= 1 || n < 2) {
        for (int i = 0; i < n; ++i) fn(i);
        return;
    }
    std::atomic<int> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::min(threads, n); ++t)
        pool.emplace_back([&] {
            for (int i; (i = next++) < n;) fn(i);
        });
    for (auto& t : pool) t.join();
}

// ---- a7: the next message of a station heard in the same sequence 30 s ago (ft8_a7.f90) ------------------------------

inline std::vector<std::string> words(const std::string& m)
{
    std::vector<std::string> w;
    size_t i = 0;
    while (i < m.size()) {
        while (i < m.size() && m[i] == ' ') ++i;
        size_t j = i;
        while (j < m.size() && m[j] != ' ') ++j;
        if (j > i) w.push_back(m.substr(i, j - i));
        i = j;
    }
    return w;
}

inline bool isGrid4(const std::string& g)
{
    return g.size() == 4 && g[0] >= 'A' && g[0] <= 'R' && g[1] >= 'A' && g[1] <= 'R' && std::isdigit((unsigned char)g[2]) &&
           std::isdigit((unsigned char)g[3]);
}

struct A7Entry {
    float dt = 0, hz = 0;
    std::string c1, c2, grid;   // c1 may be "CQ" or "CQ DX"
    bool used = false;          // the same station was decoded near here this period
};

// ft8_a7_save's table entry for a decode, or false when it has none.
inline bool a7Entry(const std::string& msg, float dt, float hz, A7Entry& e)
{
    if (msg.find('/') != std::string::npos || msg.find('<') != std::string::npos) return false;
    const auto w = words(msg);
    if (w.size() < 2 || w[0].compare(0, 3, "CQ_") == 0) return false;
    e = A7Entry{};
    e.dt = dt;
    e.hz = hz;
    if (w[0] == "CQ" && w[1].size() <= 2) {
        if (w.size() < 3) return false;
        e.c1 = "CQ " + w[1];
        e.c2 = w[2];
    } else {
        e.c1 = w[0];
        e.c2 = w[1];
    }
    if (isGrid4(w.back()) && w.back() != "RR73") e.grid = w.back();
    return true;
}

// ---- plausibility of weak decodes ------------------------------------------------------------------------------------
// Beyond WSJT-X 3.0.2. On noise almost every false decode is a message nobody sends at that level: a rare message type,
// "R" with a grid, a callsign no country issues. Only weak decodes are held to this; strong ones always pass.

inline bool plausibleWeak(const std::string& m, const uint8_t* bits, bool contest, bool hound, double snr = -99)
{
    {   // rare message types need more than the -18 dB the rest needs: -10 dB
        const int n3x = bits[71] * 4 + bits[72] * 2 + bits[73], i3x = bits[74] * 4 + bits[75] * 2 + bits[76];
        const bool rare = i3x == 3 || i3x == 5 || (i3x == 0 && n3x != 0);
        if (rare && snr >= -10) return true;
        if (!rare && snr >= -18) return true;
    }
    const int n3 = bits[71] * 4 + bits[72] * 2 + bits[73], i3 = bits[74] * 4 + bits[75] * 2 + bits[76];
    if (!contest && (i3 == 3 || i3 == 5 || (i3 == 0 && (n3 == 3 || n3 == 4)))) return false;   // contest exchanges
    if (!hound && i3 == 0 && n3 == 1) return false;                                            // Fox's multi-answers
    if (i3 == 0 && (n3 == 5 || n3 == 6)) return false;                                             // telemetry, WSPR
    const auto w = words(m);
    if (w.size() == 4 && w[2] == "R" && isGrid4(w[3])) return false;
    for (const auto& c : w) {
        if (c == "<...>" && i3 == 4) return false;
        if (c.size() >= 3 && (c[0] == '0' || c[0] == '1') && std::isalpha((unsigned char)c[1])) return false;
    }
    return true;
}

// "CALL CALL R GRID": sent only in VHF contests. An AP decode in this form off a contest is false: the AP bits fix the
// calls and leave the rest to the noise (WSJT-X makes them too: 20 m, K5PTB 8A7OLF R KR85).
inline bool rGrid(const std::string& m)
{
    const auto w = words(m);
    return w.size() == 4 && w[2] == "R" && isGrid4(w[3]);
}

// The same from the 77 bits, before anything is subtracted: i3 1 or 2, ir set, and igrid4 a grid (below 32400).
inline bool rGridBits(const uint8_t* b)
{
    const int i3 = b[74] * 4 + b[75] * 2 + b[76];
    int g = 0;
    for (int i = 59; i < 74; ++i) g = 2 * g + b[i];
    return (i3 == 1 || i3 == 2) && b[58] == 1 && g < 32400;
}

// An EU VHF contest message (i3 5) whose calls are both unknown hashes: nobody can be named in it, and off that
// contest it is almost always a false decode.
inline bool noCallKnown(const std::string& m, const uint8_t* bits)
{
    const int i3 = bits[74] * 4 + bits[75] * 2 + bits[76];
    return i3 == 5 && m.compare(0, 11, "<...> <...>") == 0;
}

struct A7Message {
    std::string text;
    std::array<uint8_t, 77> bits;   // as the sender packs them (FT4: before scrambling)
};

// The messages that may follow an entry (ft8_a7.f90's 206, reports -50..+49), with RR73 in 3.3's coding too.
inline std::vector<A7Message> a7Messages(const A7Entry& e, bool bothRr73)
{
    std::vector<A7Message> h;
    const bool cq = e.c1.compare(0, 2, "CQ") == 0;
    const std::string c1 = cq ? std::string("QU1RK") : e.c1;   // decoys, as in jt9: they compete, never win
    bool zero = false;
    auto add = [&](const std::string& t, bool ack) {
        const auto r = AetherSDR::ft8Pack77(t);
        if (r.undefined) return;
        if (!r.ok) {
            // genft8 leaves a message it cannot unpack (QU1RK fails callok) as all-zero bits, and ft8_a7d scores that
            // codeword like any other: it is what a CQ has to beat. Once is enough; it is never accepted.
            if (!ack && !zero) h.push_back({"QU1RK (bad message)", {}});
            zero = true;
            return;
        }
        std::array<uint8_t, 77> b{};
        for (int i = 0; i < 77; ++i) b[i] = uint8_t(r.bits[i]);
        if (ack) {   // WSJT-X 3.3's RR73: igrid4 = 32403 instead of the grid RR73
            if (r.i3 != 1) return;
            for (int i = 0; i < 15; ++i) b[59 + i] = (32403 >> (14 - i)) & 1;
        }
        h.push_back({t, b});
    };
    const std::string base = c1 + " " + e.c2;
    add(base, false);
    add(base + " RRR", false);
    add(base + " RR73", false);
    if (bothRr73) add(base + " RR73", true);
    add(base + " 73", false);
    add(e.grid.empty() ? "CQ " + e.c2 : "CQ " + e.c2 + " " + e.grid, false);
    if (!e.grid.empty()) add(base + " " + e.grid, false);
    char rpt[8];
    for (int s = -50; s <= 49; ++s) {
        std::snprintf(rpt, sizeof rpt, "%+03d", s);
        add(base + " " + rpt, false);
        add(base + " R" + rpt, false);
    }
    return h;
}

}  // namespace dec
