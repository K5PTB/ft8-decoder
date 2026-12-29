# ft8dec

An FT8/FT4 decoder in C++20. It speaks the receive side of WSJT-X 3.3's `wsjt-codec` protocol, so a program that drives
`wsjt-codec` can drive this instead. Scored with `~/ft8-bench`.

    cmake -G Ninja -S . -B build && cmake --build build && ./build/unit_tests

The first stage follows WSJT-X 3.0.2's single-threaded FT8 decoder step by step; the code is new. The message packer
(`src/Ft8Pack77.*`, `src/Ft4Encode.*`) comes from AetherSDR's FT8 encoder, which was checked against WSJT-X's own
ft8code and ft4code. FFTs: pocketfft (BSD licence, `third_party/`).

Licence: GPL-3.0, as WSJT-X, whose algorithms and code tables it uses (Copyright (C) 2001-2026 by Joseph Taylor, K1JT,
and other members of the WSJT Development Group).
