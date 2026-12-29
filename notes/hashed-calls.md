# Hashed calls: a bug to fix, and an idea for collisions

2026-12-29, from comparing hashed calls between ft8dec 0.1-b9a79cf and WSJT-X 3.3.0-beta14 on Paul's 133
recordings.

## How hashed calls work

A call that does not fit the standard 28-bit field (W1AW/8OH, PJ4/K1ABC), and the other call in some message types,
travels as a hash: 22 bits in standard messages, 12 bits in type 4 messages (`W1AW/8OH <W3ICM> 73`), 10 bits in
DXpedition messages. The receiver keeps a table from hash to call, filled from every message in which a call is
sent in full, and prints `<...>` for a hash it does not know. WSJT-X's table (lib/77bit/packjt77.f90) and ours
(src/Ft8Pack77.cpp, `HashTable`) are the same:

- 10 and 12 bits: one call per hash value, indexed directly. A later call with the same hash replaces the earlier one.
- 22 bits: a list of the last 1000 calls, newest first.

On the recordings both decoders fill in about the same number of hashed calls (ft8dec 338, beta14 326).

## Bug: the operator's call and the DX call are not used

WSJT-X checks two calls before its table, which this port leaves out:

- **My Call wins any hash it matches** (packjt77.f90 lines 538, 647-658, 683, 400): `if (n12 == hashmy12)
  call = <mycall>`. My Call is never stored in the table itself (line 166, `cw.ne.mycall13`), because this check
  covers it.
- **The DX call is stored in the table each slot** (lib/ft8/ft8apset.f90 line 28, `save_hash_call(hiscall)`) and
  wins 10-bit hashes (line 397).

The port came from AetherSDR's encoder side, where `mycall13` and `dxcall13` are blank (ft8code), so the checks
were dropped (Ft8Pack77.cpp lines 273, 1566-1569). `ft8RememberCall` exists but nothing calls it.

**What goes wrong:** when a station with a nonstandard call answers you, it sends your call hashed, for example
`<K5PTB> W1AW/8OH RR73`. The decoder never decodes your own transmissions, so unless it has heard someone else send
K5PTB in full, it prints `<...> W1AW/8OH RR73`. Neither the operator nor AetherSDR can then see that the message is
addressed to them. This is exactly the W1AW/x portable-station case that fills these recordings.

**Fix:**
- Give `Ft8HashBook` the station's My Call and DX call, set from the configure message.
- In unpack, apply WSJT-X's checks in WSJT-X's order: My Call first for 10, 12 and 22 bits, then the DX call for
  10 bits, then the table.
- Save the DX call into the table each slot, as ft8apset does.
- Do this for FT8 and FT4.
- Also drop the encoder's `hash 0 -> "<>"` quirk on the receive side.

**Test:** a unit test that unpacks `<K5PTB> W1AW/8OH RR73` with an empty table and My Call K5PTB, and gets the full
message.

## Idea: choose between calls that share a hash

**The case seen:** 40 m, 00:53:15 UTC. Both decoders decoded the same signal at 402 Hz:

- beta14: `W1AW/8OH <N4TRD> 73`
- ft8dec: `W1AW/8OH <W3ICM> 73`

The slots before show that W3ICM is right. At 597 Hz, W1AW/8OH sent `W3ICM <...> -03` and `<W3ICM> W1AW/8OH RRR`.
At 402 Hz, W3ICM sent `<...> W3ICM R-14`. N4TRD and W3ICM share a 12-bit hash. N4TRD was decoded in the same slot,
just before the 73 in beta14's order and just after it in ours. Both decoders keep the most recent call, so ours
was right by luck.

**How often:** a 12-bit hash has 4096 values. A busy band session hears a few hundred calls, so roughly one hash in
ten to twenty has a second call by the end of an evening. Events full of portable calls, like the W1AW/x stations
here, make type 4 messages common.

**Proposal:** keep a short history per hash value instead of one call, and resolve with context.

1. **Store:** for each 10- and 12-bit value, up to 4 calls, each with the slot it was last heard in, its audio
   frequency, and the calls it appeared with in the same message (its QSO partners).
2. **Resolve,** in order:
   1. My Call (as WSJT-X does).
   2. A candidate that appeared with the other call of this message in the last few minutes. Here W3ICM was in
      messages with W1AW/8OH; N4TRD was not.
   3. A candidate last heard within a few Hz of this message's frequency, when the hashed call is the sender. In
      type 4 the hashed call is the sender when it comes second, or in a 73 or RR73.
   4. The most recent candidate, which is WSJT-X's rule.
3. **22 bits:** collisions are about 1000 times rarer; keep the list as it is.

**Cost:** small, since only unpack changes and the decoder itself is untouched. Rule 4 keeps WSJT-X's behaviour
whenever there is no context, so it cannot do worse than WSJT-X except when the context is misleading.

**Testing it:** the recordings have no ground truth and only one collision. Build a bench set from the `series`
generator. Use pairs of calls chosen to collide on 12 bits, both active in the same session and one of them
working a nonstandard call. Score how often each rule names the right call. Check the recordings for any message
whose rendering changes, and read each one by hand.

## Also found: a bench artifact

20 decodes counted as beta14-only are `<W1AW/0KS> ...` against our `<...> ...`. The bench splits the 40 m AGC-medium
session into tuning and held-back parts, and each starts with an empty table. In the held-back part's first slot,
beta14 decoded a -25 dB `CQ W1AW/0KS` and we did not. The bench should count a hashed call printed differently as
the same decode, by matching on the message with `<...>` and `<call>` treated alike.
