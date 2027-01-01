# What ft8dec improves over the WSJT-X 3.3 decoder

ft8dec build 0.1-8e1190a against WSJT-X 3.3.0-beta14 (`wsjt-codec`), both at Deep. Measured 2026-12-31.
WSJT-Z 2.0.24, an unofficial version of WSJT-X by SQ9FVE, is included for FT8. Its hybrid decoder runs WSJT-X's multithreaded decoder,
removes what that found, then runs the standard decoder on the rest. It was built from its author's source and not run on FT4.

ft8dec starts from WSJT-X's own decoder: the algorithms of 3.0.2's standard decoder, rewritten in C++. Everything below
was added to that. Without the WSJT-X developers' work there would be nothing to improve.

## The result

FT8, on recordings and test signals that were not used while developing:

| FT8 | WSJT-X 3.3 beta14 | WSJT-Z 2.0.24 | ft8dec | ft8dec against beta14 |
|---|---|---|---|---|
| Decodes in 96 recorded slots (20, 30 and 40 m) | 5,531 | 6,072 | 6,530 | +18% |
| Decodes, 4 ft whip, 20 m, 100 slots | 1,947 | 2,108 | 2,214 | +14% |
| Decodes, Hustler 6BTV, 20 m, 49 slots | 2,772 | 3,033 | 3,217 | +16% |
| Test signals added to real recordings, found at -8 dB | 56% | 56% | 75% | +19 points |
| The same at -11 dB | 45% | 52% | 70% | +24 points |
| The same at -14 dB | 25% | 24% | 41% | +16 points |
| Weakest signal found half the time, steady signal in plain noise | -21.1 dB | -21.4 dB | -22.3 dB | 1.2 dB |
| The same with heavy fading | -18.7 dB | -18.9 dB | -19.0 dB | 0.3 dB |
| Messages found in simulated weak QSOs | 62% | 64% | 72% | +10 points |
| Reply from the station you are working, at -24 dB | 50% | 80% | 85% | +35 points |

Of the 613 added signals at -17 dB and up that beta14 missed, ft8dec found 165. It missed 4 that beta14 found.
WSJT-Z found 47 of the 613 and missed 32 that beta14 found.

| FT4 | WSJT-X 3.3 beta14 | ft8dec | Change |
|---|---|---|---|
| Decodes in the recordings | 833 | 904 | +9% |
| Messages found in simulated weak QSOs | 57% | 61% | +4 points |
| Reply from the station you are working, at -20 dB | 28% | 48% | +20 points |
| Weakest signal found half the time, steady / fading | -17.7 / -15.5 dB | -17.8 / -15.8 dB | 0.1 / 0.3 dB |

**False decodes.** In 200 slots of pure noise, none of the three made any. In the simulated crowded bands and QSOs, FT8 gave
3 for ft8dec, 1 for WSJT-Z and none for beta14; FT4 gave none for ft8dec or beta14. Told of a QSO with a station that was not on the air, over 894
slots, ft8dec and WSJT-Z made 0 false replies and beta14 4.

**Are the extra decodes real?** On the whip, 197 of ft8dec's extra decodes came from the audio alone, not from messages heard
in the slots before. For 177 of them there is other evidence: a call in the message was heard on the 6BTV 8 miles away
minutes later, or beta14 decoded the same message in another slot. A call heard on the 6BTV appears in 83% of these extras, against
91% of beta14's own decodes, so a few may be false.

## CPU and elapsed time

Apple M2, four busy 20 m slots, best of three runs, seconds per slot. Elapsed is how long you wait; CPU adds up all cores.

| FT8 | Elapsed | CPU | Decodes |
|---|---|---|---|
| beta14 Deep | 1.00 | 0.99 | 211 |
| beta14 Deep, its multithreaded decoder | 0.28 | 1.12 | 204 |
| WSJT-Z, its default start, 8 threads | 4.01 | 8.86 | 216 |
| **ft8dec Deep, all cores** | **0.70** | **3.21** | **228** |
| ft8dec Deep, one core | 2.42 | 2.40 | 228 |
| beta14 Normal | 0.50 | 0.49 | 192 |
| ft8dec Normal, all cores | 0.40 | 1.46 | 221 |
| ft8dec Normal, one core | 1.12 | 1.12 | 221 |
| beta14 Fast | 0.18 | 0.18 | 141 |
| ft8dec Fast, all cores | 0.31 | 1.07 | 182 |
| ft8dec Fast, one core | 0.81 | 0.80 | 182 |

- At Deep, ft8dec uses 2.4 times the CPU of beta14 on one core and 3.2 times on all cores. On all cores it still finishes sooner
  than beta14's standard decoder, but not sooner than beta14's multithreaded one.
- ft8dec's Normal takes about the CPU of beta14's Deep and found more on these slots (221 against 211).
- With live audio, ft8dec starts at 11.8, 13.5 and 14.4 s into the slot, as WSJT-X does. All three together, all cores: 1.13 s
  elapsed, 5.36 s CPU.
- FT4 at Deep: beta14 0.08 s CPU; ft8dec 0.16 s on one core, or 0.05 s elapsed on all cores.

Slower computers, FT8 Deep, seconds per slot for a single decode (build 0.1-d1c9afe; the current one needs about 5% more):

| | All cores, elapsed | One core |
|---|---|---|
| Raspberry Pi 5 | 1.8 | 4.6 |
| Windows laptop, Core i3-1115G4 | 2.3 | 4.4 (WSJT-X 3.0.2: 5.0) |

beta14 was not timed on these two.

## The improvements

The figures show what each step gained when it was added, against ft8dec just before it. They come from different test sets and
overlap, so they do not add up to the totals above.

### Signals hidden under other signals (where most of the gain is)

| Improvement | How it works | Measured |
|---|---|---|
| More exact subtraction | WSJT-X removes a decoded signal at the nearest 5 ms and 0.5 Hz. ft8dec first fits its exact time and frequency | What is left of a strong signal: from -20 dB to -40 dB or lower. Crowded band: 89.5 to 93.4% found |
| Subtract again, search again | Once the neighbours are gone, every signal is fitted and removed again, followed by up to four more searches | Recordings: 4,158 to 4,583 decodes (+10%) |
| Finer timing and noise weighting | The sync is refined by adding symbols in phase. Later searches trust each tone less where a neighbour left noise | Signals on top of a station: 41.5 to 49.7% found. Recordings: +4%. Together also 0.6 dB in plain noise |
| A third start time per frequency | WSJT-X's standard decoder tries two; a third finds another station on that frequency with other timing. Idea from WSJT-Z | Recordings: 6,447 to 6,474 decodes, for about 5% more CPU |
| Steady carriers removed first | A constant tone is taken out before decoding | About 2 more decodes per ten 40 m slots |

### Weak signals

| Improvement | How it works | Measured |
|---|---|---|
| Repeated demodulation | What is still undecoded is demodulated and decoded in turns, each helping the other | Plain noise: -21.7 to -22.3 dB. Weak QSOs: 68.2 to 71.9%. About 10% more CPU |
| Better tone statistics | Two more estimates of each bit, using the signal's own level around each symbol | 0.03 dB in noise, 0.12 dB with fading |
| Adding repeats together | A signal that is seen but not decoded is added to the same station's next transmission | 1 to 7 more decodes per ten slots |
| The whole last symbol block | Symbols are read to 15 s (WSJT-X: 14.06 s), which helps stations that start late | Not measured separately |

### Your own QSO

| Improvement | How it works | Measured |
|---|---|---|
| Both forms of RR73 | WSJT-X 3.3 codes RR73 differently from 3.0 and 3.2, so with very weak signals each can miss the other's. ft8dec tries both | beta14 found 55 of 60 weak RR73s sent by 3.3, but 33 of 60 sent by 3.0.2 |
| Messages to others by the station you are calling | Shows when that station is finishing with someone else. WSJT-X's multithreaded decoder does this too | Its RR73 to someone else at -23 dB: 5 to 20 of 40 found |

### Fewer false decodes

| Improvement | How it works | Measured |
|---|---|---|
| Your call must be in the audio | Decoders guess that a weak message is for you and test the guess. ft8dec keeps it only if your call shows in the audio itself | 99% of real calls kept, 37 of 40 false ones rejected |
| So must the other station's | The same when both calls were assumed | Absent station, 921 slots: 3 false replies to 0, no real ones lost |
| A message to someone else is not yours | If another possible message fits nearly as well, the match must be better | 17 of 17 false replies gone, 124 of 125 real ones kept |
| Plausibility | Very weak decodes must be messages people actually send | Simulated bands: 10 false decodes to 2 |

### Speed and reporting

| Improvement | How it works | Measured |
|---|---|---|
| Same decodes on any number of cores | The work is split so that the result does not depend on the core count | Deep on the M2: 2.42 s on one core, 0.70 s on all |
| Decodes sent as they are found | Messages with your call go out first; only the last few wait for the slow steps | The same 4,659 decodes over 80 slots, most of them sooner |
| Reported signal strength | Measured against the noise left once all decoded signals are removed | Agrees with beta14 on recordings, and with the true value in simulated crowds from -20 to +26 dB |

## Limits of these numbers

- The recordings are from two locations over a few days, on 20, 30 and 40 m.
- beta14 is a beta; the final WSJT-X 3.3 may differ.
- Contests and Fox/Hound have not been tested.
