// FT8/FT4 tool. Derived from WSJT-X (GPL-3.0); WSJT-X and its modes are Copyright (C)
// 2001-2026 by Joseph Taylor, K1JT, and other members of the WSJT Development Group.
// WSJT-X's full copyright notice: src/models/Ft8WsjtxCredit.h.
#pragma once
// FT8/FT4 tool, transmit: a message to its 77 bits and FT8 tones. A port of the pack side of WSJT-X 3.0.2's
// lib/77bit/packjt77.f90 (pack77 and the pack77_xx routines, pack28, the callsign hashes, packtext77), of the
// unpack side needed to read the bits back as a receiver would (unpack77, unpack28, unpacktext77), and of the
// tone part of lib/ft8/genft8.f90. tools/ft8-encoder compares it with WSJT-X's own ft8code and ft4code.
//
// Each call starts with an empty table of hashed calls, as ft8code does. The ...var routines (packjt77.f90 from line
// 1737) are the multithreaded decoder's copies and are not ported.
//
// Pure: no Qt, no state, nothing here touches a radio or an audio device.

#include <memory>
#include <string>
#include <vector>

namespace AetherSDR {

struct Ft8Pack77Result {
    int i3 = -1;                  // as pack77 leaves it
    int n3 = -1;                  // as pack77 leaves it (ft8code prints it only for i3 0)
    bool ok = false;              // unpack77 succeeded; false = genft8's "*** bad message ***"
    std::string c77;              // the 77 characters pack77 wrote ('*' where a field overflowed)
    std::string echo;             // msgsent: what unpack77 makes of the bits, trailing blanks cut
    std::vector<int> bits;        // 77 source bits, all zero when !ok (as genft8 leaves them)
    bool undefined = false;       // the Fortran read an unset variable or failed at run time: ft8code's answer is
                                  // whatever the stack held, so the result is not to be trusted or compared
    std::vector<int> tones;       // 79 tones, all zero when !ok (genft8 skips the encoding; ft8code prints zeros)
};

// fmtmsg + genft8's pack77/unpack77: message (at most 37 characters are used)
// to bits and echo.
Ft8Pack77Result ft8Pack77(const std::string& message);

// The 79 FT8 tones (genft8.f90, from get_ft8_tones_from_77bits) for 77 bits.
// Empty when bits is not 77 entries of 0/1.
std::vector<int> ft8Tones(const std::vector<int>& bits77);

// ft8code's type name for i3 (and n3 when i3 is 0): "Standard msg", "Free text", ...
std::string ft8Pack77TypeName(int i3, int n3);

// Receiving: the table of hashed calls a receiver builds from what it has decoded, kept between messages.
class Ft8HashBook {
public:
    Ft8HashBook();
    ~Ft8HashBook();
    struct Impl;
    std::unique_ptr<Impl> d;
};

// unpack77 of a received message (77 bits of 0/1), with the hashed calls this book knows; stores the calls it reads.
// ok is false where WSJT-X's unpack77 fails or where the Fortran would read undefined values.
std::string ft8Unpack77(Ft8HashBook& book, const std::vector<int>& bits77, bool& ok);
// Remembers a call, as if decoded (for <...> hashes of the operator's own call and the DX call).
void ft8RememberCall(Ft8HashBook& book, const std::string& call);
// The operator's call and the DX call (blank for none), as WSJT-X's mycall13 and dxcall13: in received messages My Call
// stands in for any hash it matches and the DX call for 10-bit hashes; the DX call is also remembered, as ft8apset does.
void ft8SetStation(Ft8HashBook& book, const std::string& myCall, const std::string& dxCall);

} // namespace AetherSDR
