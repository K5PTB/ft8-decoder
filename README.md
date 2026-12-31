# ft8dec

An FT8 and FT4 decoder in C++20. It speaks the receive side of WSJT-X 3.3's `wsjt-codec` protocol, so a program that
drives `wsjt-codec` can drive this instead. Scored with `~/ft8-bench` (see its README).

    cmake -G Ninja -S . -B build && cmake --build build && ./build/unit_tests
    ./build/ft8dec -v

Licence: GPL-3.0, as WSJT-X, whose algorithms and code tables it uses (Copyright (C) 2001-2026 by Joseph Taylor, K1JT,
and other members of the WSJT Development Group). The message packer (`src/Ft8Pack77.*`, `src/Ft4Encode.*`) comes from
AetherSDR's FT8 encoder, which was checked against WSJT-X's own ft8code and ft4code. FFTs: pocketfft (BSD,
`third_party/`). Ideas for FT4 from WS 3.2.1 (wsjtx-improved, Uwe Risse DG2YCB, GPL-3.0).

## How it works

The base is WSJT-X 3.0.2's standard decoder, step by step: candidates from Costas sync on a spectrogram, down-conversion
to 200 Hz (FT8) or 667 Hz (FT4), fine sync, bit metrics over 1, 2 and 3 (FT4: 4) symbols, belief propagation and ordered
statistics, subtraction of each decode, three passes, a priori (AP) decoding, a7 and (FT8) a8. A pass decodes all its
candidates in parallel against the same audio and then subtracts them in order, which is what jt9 does within a pass, so
the result does not depend on the number of threads.

Added, each measured on the bench (FT8 unless noted):

| Addition | What it does | Measured |
|---|---|---|
| Fitted subtraction | each decode's start and frequency are fitted (200 Hz baseband, fractional delays) before it is subtracted; jt9 subtracts on its 5 ms and 0.5 Hz grid | a strong signal off the grid was left at -20 dB, now -40 to -44 dB; crowd 89.5 -> 93.4% |
| Refit and extra passes | every signal is subtracted again once its neighbours are gone, then up to four more passes and a7 | real recordings 4158 -> 4583 decodes |
| a7, a8 with both RR73 codings | WSJT-X 3.3 codes RR73 differently from 3.0/3.2; both are tried | see `~/ft8-bench/notes/RR73-in-3.3.md` |
| Likelihood metrics | two more LLR sets from noncoherent likelihoods with the signal's own level near each symbol | +0.03 dB clean, +0.12 dB with fading |
| Coherent last sync step | after jt9's search, each sync array's 7 symbols are added coherently over +-15 ms and +-1 Hz (1/8 Hz steps) | clean signals 50% point -21.12 -> -21.69 dB together with the next line |
| Noise-weighted metrics | in the passes after the first, two more LLR sets with each symbol and tone weighted by its own noise, so what a neighbour leaves counts for less | signals added over a station 41.5 -> 49.7% found together with the line above; recordings +4% decodes |
| Iterative demodulation (off: `FT8DEC_ITERATIVE=0`) | on what is left at the end, demodulation and decoding take turns: likely tones trace the carrier, and the tones are judged again by phase | held back: clean 50% point -21.68 -> -22.29 dB, weak QSOs 68.2 -> 71.9% found; little on a crowded band; about 10% more CPU |
| My call must be in the audio | a decode that assumed only my call (AP type 2) is kept only if the audio before the assumption supports it | held back: 99% of real calls kept, 37 of 40 false ones rejected |
| The DX call too | the same for a decode that assumed both calls or the whole message (AP types 3 to 6); an early stage takes an a8 message only if it is the clear winner | told of a QSO with a station that is not there: 0 false replies in 921 slots, 3 before; real replies down to -24 dB: none lost |
| No reply made of a message to someone else | an a8 message with another possible one within 80% of it is kept only if at least 0.77 of the peak power lies on its tones | the DX station weakly calling others, held back: 17 of 17 false replies gone, 124 of 125 real ones kept |
| Second start time | a third start, at least 0.2 s from the first two, is tried on each frequency: another station there (the idea is WSJT-Z's, by SQ9FVE) | held-back recordings 6447 -> 6474 decodes, no more false ones, about 5% more CPU |
| The DX station's other QSOs | with a DX call set, its messages to others are looked for at its frequency (any, RR73, 73), as WSJT-X's multithreaded decoder does, and must be supported by the audio (`FT8DEC_DXTRACK=0`: off) | its RR73 to someone else at -23 dB: 5 -> 20 of 40; no false decode naming an absent station in 1815 slots |
| Sent as they are ready | the final stage sends messages with my call before its refinement, and everything found so far before the iterative step; only the last few extras wait for the end (`FT8DEC_SOFAR=0`: all at the end) | 80 slots: the same 4,659 decodes; SNR within 1 dB of the final one for 99.6% |
| Repeats | a signal sync finds but nothing decodes is added to the same station's next transmission | +1 to +7 decodes per ten real slots |
| Carriers | steady carriers (a spike 20 dB over its +-4 Hz) are taken out first | +2 per ten 40 m slots |
| 15 s symbols | FT8 symbols are read to 15 s (jt9: 14.06 s), so late stations keep their last sync block | |
| Plausibility | weak decodes must be messages people send at that level: no rare types (contest, Fox, WSPR, telemetry) below -10 dB unless that activity is set, no "R grid", no call starting with 0 or 1 below -18 dB | false decodes 10 -> 2 on the synthetic sets |
| Reported SNR | measured against the noise left once every decode is subtracted (each bin's mean over the slot, then the 30% point within 300 Hz, as jt9's baseline), less the noise the smoothed fit lets through; the decoder's gates keep their own estimate, so the decodes do not change | signals added to real recordings read as beta14 reads them; crowds read the true SNR from -20 to +26 dB (before: weak signals 5-9 dB high, strong ones in crowds up to 10 dB low) |
| Plausibility at the reported SNR | the check above runs again at the end of the slot on the reported SNR; an EU VHF message with neither call known is rejected unless contest is set | two false `<...> <...> R 581040 AB25UA`-type decodes on 40 m gone |
| AP for the operator | an AP decode of types 2-6 that lies within 3 Hz and 0.3 s of another decode is dropped | the one false decode naming K5PTB on the recordings gone; four real weak decodes jt9's weak-sync rule would have cost are kept |
| FT4 | WS 3.2.1's two extra metrics and later start times, plus all of the above that applies | finds all jt9 3.0.2 and WS 3.2.1 find on the FT4 recordings |

Ported from WSJT-X and missing until 2026-12-29: My Call and the DX call in the hash table (packjt77's mycall13 and
dxcall13: a station with a portable call answering you was shown as `<...>`), and a7 for CQ calls (genft8's all-zero
codeword is the decoy a CQ must beat; without it a7 never decoded a CQ). See `notes/hashed-calls.md`.

Tried and left off: a faster-following subtraction for strong signals (worse on real recordings), ordered statistics with
triple flips (+0.02 dB). Near the threshold most missed signals had a well-synced candidate and still failed, so neither
the candidate search nor a deeper code search is the limit in clean noise; the gains are on crowded, fading bands.

## Protocol

`ready` names the program: `"decoder":"ft8dec"`, `"version"`, `"modes":["FT8","FT4"]`. Configure keys read: mode,
trperiod, depth, nfa, nfb, rxfreq, tx_audio_offset_hz, mycall, mygrid, his_call, his_grid, qso_progress_state, utc,
ft8_ap_on, ap_cq_only, ap_width_hz, ft8_threads, multithreaded_ft8 (off: one thread; WSJT-X's separate
multithreaded decoder is not copied, since the decodes here do not depend on the thread count), live_audio, busy_events.
Commands: flush, discontinuity, cancel, halt. Output: ready (with `"live_audio":true`), decode (time, snr, dt, freq,
message, ap, pass: the stage's half-symbol; plus hard, and step: the decoder's own pass), decode_finished, busy,
pass_skipped, error.

From a file (`live_audio` false), each period decodes once, when its audio is complete. From live audio, as WSJT-X does:
FT8 decodes at 41, 47 and 50 half-symbols (11.8, 13.5 and 14.4 s into the slot), FT4 once at 21 (6.05 s). The early
stages decode what has arrived (the passes, a7 and a8, no refinement); the final is the full decode of the 14.4 s, and
sends only what the period has not sent. Decoding runs on its own thread, so audio keeps coming in: an early stage due
while the decoder is still busy is skipped (`pass_skipped`), and one still running when the final is due stops at its
next pass. `FT8DEC_STAGES=1` runs the early stages from a file too, to measure them; `FT8DEC_LIVE_FINAL` moves the
live final (in half-symbols, 42 to 52).

Experiments: `FT8DEC_*` environment variables switch the additions (see `src/main.cpp`); `FT8DEC_TRACE=hz,dt` and
`FT8DEC_TRUTH=message` show what happened to one signal; `FT8DEC_RESIDUE=file` writes the audio after all subtractions.

## Speed

Busy 40 m slot, Apple M2: about 2.5 s on one core (jt9 3.0.2: 6 s), 1.4 s with 8 threads while the machine was loaded.
