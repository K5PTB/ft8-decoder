"""Robustness: the program must answer every period and never crash. Run: python3 tests/robust.py build/ft8dec"""
import json, os, struct, subprocess, sys, wave, glob, random
P = sys.argv[1] if len(sys.argv) > 1 else "build/ft8dec"
fr = lambda k, b: bytes([k]) + struct.pack("<I", len(b)) + b
cfg = lambda **k: fr(2, json.dumps(dict(t="configure", **k)).encode())
H = b"WSJT\x00\x01\x0c\x00"
rec = sorted(glob.glob(os.path.expanduser("~/ft8-bench/recordings/40m-agcoff/*.wav")))[0]
pcm = wave.open(rec).readframes(180000)
rnd = random.Random(1)
cases = {
    "silence": H + cfg(mode="FT8", depth=3) + fr(1, bytes(360000)),
    "full scale noise": H + cfg(mode="FT8") + fr(1, b"".join(struct.pack("<h", rnd.choice((-32768, 32767))) for _ in range(180000))),
    "short last period + flush": H + cfg(mode="FT8") + fr(1, pcm[:100000]) + cfg(t2=1) + fr(2, b'{"t":"flush"}'),
    "mode change": H + cfg(mode="FT8") + fr(1, pcm) + cfg(mode="FT4") + fr(1, pcm[:180000]) + cfg(mode="FT8") + fr(1, pcm),
    "bad frames": H + fr(2, b"{not json") + fr(1, b"\x01") + fr(9, b"xx") + cfg(mode="FT8", depth=99, nfa=-5, nfb=99999) + fr(1, pcm),
    "odd calls": H + cfg(mode="FT8", mycall="", his_call="Q", his_grid="ZZ99", qso_progress_state=9, rxfreq=-100) + fr(1, pcm),
    "no audio": H + cfg(mode="FT8"),
    "thread counts": H + cfg(mode="FT8", ft8_threads=100000) + fr(1, pcm) + cfg(ft8_threads=-3, multithreaded_ft8=False) + fr(1, pcm),
}
bad = 0
for name, data in cases.items():
    p = subprocess.run([P], input=data, capture_output=True, timeout=120)
    lines = [json.loads(l) for l in p.stdout.decode().splitlines()]
    fin = sum(1 for l in lines if l["t"] == "decode_finished")
    ok = p.returncode == 0 and lines and lines[0]["t"] == "ready"
    print(f"{'ok  ' if ok else 'FAIL'} {name}: exit {p.returncode}, {fin} periods, {sum(1 for l in lines if l['t'] == 'decode')} decodes, errors {[l.get('msg') for l in lines if l['t'] == 'error']}")
    bad += not ok
# One thread or all of them: the same decodes (the switch only changes the speed)
run = lambda **k: sorted((l["message"], l["snr"], l["freq"]) for l in map(json.loads, subprocess.run(
    [P], input=H + cfg(mode="FT8", **k) + fr(1, pcm), capture_output=True, timeout=120).stdout.decode().splitlines()) if l["t"] == "decode")
one, every = run(multithreaded_ft8=False), run(multithreaded_ft8=True, ft8_threads=0)
same = one == every and len(one) > 0
print(f"{'ok  ' if same else 'FAIL'} one thread and all threads: {len(one)} and {len(every)} decodes, {'the same' if one == every else 'different'}")
bad += not same
# Regressions on Paul's recordings, where every decode naming K5PTB is false: he was not transmitting.
def replay(names, folder="40m-agcmed"):
    d = os.path.expanduser(f"~/ft8-bench/recordings/{folder}/")
    data = H + cfg(mode="FT8", depth=3, nfa=200, nfb=3000, mycall="K5PTB", mygrid="EM13", ft8_ap_on=True)
    for n in names: data += cfg(utc=n) + fr(1, wave.open(f"{d}261229_{n}.wav").readframes(180000))
    out = [json.loads(l) for l in subprocess.run([P], input=data, capture_output=True, timeout=300).stdout.decode().splitlines()]
    return {(l["time"], l["message"]) for l in out if l["t"] == "decode"}
got = replay(["011415", "011430", "011445", "011500"]) | replay(["011915", "011930", "011945", "012000", "012015", "012030", "012045"])
day20 = replay(["162015", "162030", "162045"], "20m-ft8-day-agcoff") | replay(["163615", "163630", "163645", "163700", "163715"], "20m-ft8-day-agcoff")
got |= day20
for what, ok in [("a7 decodes a CQ: CQ W6ING FM07 at 011500", ("011500", "CQ W6ING FM07") in got),
                 ("a7 decodes a CQ: CQ VE3MVW FN03 at 012045", ("012045", "CQ VE3MVW FN03") in got),
                 ("a weak reply beside a strong station: K2CD K7LNY R-11 at 162045", ("162045", "K2CD K7LNY R-11") in day20),
                 ("no false AP decode naming K5PTB", not any("K5PTB" in m for _, m in got))]:
    print(f"{'ok  ' if ok else 'FAIL'} {what}")
    bad += not ok
# The early stages make no decode assuming the message is for the operator: on the bench's noise slot 6 the 41 stage
# made K5PTB GU1BLT AJ17 (0.1-3ae7ac8). FT8DEC_STAGES runs the stages on a file as live audio would.
noise6 = os.path.expanduser("~/ft8-bench/data/tune-full/noise-FT8/6.wav")
if os.path.exists(noise6):
    out = subprocess.run([P], input=H + cfg(mode="FT8", depth=3, mycall="K5PTB", mygrid="EM13", rxfreq=1500, ft8_ap_on=True) +
                         fr(1, wave.open(noise6).readframes(180000)), capture_output=True, timeout=120,
                         env=dict(os.environ, FT8DEC_STAGES="1")).stdout.decode().splitlines()
    early = [l["message"] for l in map(json.loads, out) if l["t"] == "decode"]
    ok = not any("K5PTB" in m for m in early)
    print(f"{'ok  ' if ok else 'FAIL'} early stages: no decode naming K5PTB in pure noise ({early})")
    bad += not ok
# The coherent last sync step, the noise-weighted metrics and the iterative pass, on two bench files: each check must fail with its part off.
def bench_file(path, station=None, **env):
    st = station or {}
    qso = dict(his_call=st["his_call"], his_grid=st["his_grid"], qso_progress_state=st["progress"], txfreq=st["rx_hz"]) if st else {}
    out = subprocess.run([P], input=H + cfg(mode="FT8", depth=3, mycall="K5PTB", mygrid="EM13", rxfreq=st.get("rx_hz", 1500), ft8_ap_on=True, **qso) +
                         fr(1, wave.open(path).readframes(180000)), capture_output=True, timeout=120, env=dict(os.environ, **env)).stdout.decode().splitlines()
    return {l["message"] for l in map(json.loads, out) if l["t"] == "decode"}
data = os.path.expanduser("~/ft8-bench/data/tune-full/")
if os.path.exists(data + "clean-FT8.json"):
    f = next(f for f in json.load(open(data + "clean-FT8.json")) if f["key"] == "awgn_-21.5_0")
    sent = {s["msg"] for s in f["signals"]}
    on, off = (len(sent & bench_file(f["wavs"][0], FT8DEC_FINESYNC=v, FT8DEC_ITERATIVE="0")) for v in ("1", "0"))
    ok = on >= 12 and off < 12
    print(f"{'ok  ' if ok else 'FAIL'} finer sync: {on} of {len(sent)} signals at -21.5 dB (without it {off})")
    bad += not ok
    it = len(sent & bench_file(f["wavs"][0]))
    ok = it >= 20 and on < 20
    print(f"{'ok  ' if ok else 'FAIL'} iterative demodulation: {it} of {len(sent)} signals at -21.5 dB (without it {on})")
    bad += not ok
    f = data + "inject-FT8/261229_162430_-14_24.wav"
    on, off = ("KG5FLJ N2EK JJ92" in bench_file(f, FT8DEC_WEIGHTED=v, FT8DEC_ITERATIVE="0") for v in ("1", "0"))
    ok = on and not off
    print(f"{'ok  ' if ok else 'FAIL'} noise weighting: a -14 dB signal among stations found, and not without it")
    bad += not ok
# A false message to the operator, on the whip recording of 2026-12-30 (he was not transmitting): the check on AP type 2 drops
# it. And real calls to him, without a DX call set, still come through.
f = os.path.expanduser("~/ft8-bench/recordings/20m-whip-agcoff/261230_161230.wav")
if os.path.exists(f):
    on, off = (any("K5PTB" in m for m in bench_file(f, FT8DEC_APCHECK=v)) for v in ("1", "0"))
    ok = off and not on
    print(f"{'ok  ' if ok else 'FAIL'} the false K5PTB UB9XHR ER70 is dropped, and made without the check")
    bad += not ok
if os.path.exists(data + "qso-FT8.json"):
    q = [f for f in json.load(open(data + "qso-FT8.json")) if f["signals"][0]["snr"] == -21][::4]
    on, off = (sum(f["signals"][0]["msg"] in bench_file(f["wavs"][0], FT8DEC_APCHECK=v) for f in q) for v in ("1", "0"))
    ok = len(q) >= 8 and off - on <= 1 and on >= 0.8 * len(q)
    print(f"{'ok  ' if ok else 'FAIL'} calls to K5PTB at -21 dB: {on} of {len(q)} (without the check {off})")
    bad += not ok
# The same for messages that assume the DX call too: a false RR73 from a station that was not on the air (30 m, 2026-12-29) is
# dropped, and real replies from the station being worked still come through (FT8DEC_APCHECK=2: only the check on type 2).
f = os.path.expanduser("~/ft8-bench/recordings/check/30m-agcoff/261229_010245.wav")
if os.path.exists(f):
    st = dict(his_call="WF4F", his_grid="LG17", progress=4, rx_hz=1883)
    on, off = (any("WF4F" in m for m in bench_file(f, st, FT8DEC_APCHECK=v)) for v in ("1", "2"))
    ok = off and not on
    print(f"{'ok  ' if ok else 'FAIL'} the false K5PTB WF4F RR73 is dropped, and made without the check")
    bad += not ok
if os.path.exists(data + "qso-FT8.json"):
    q = [f for f in json.load(open(data + "qso-FT8.json")) if f["signals"][0]["snr"] == -23][::4]
    on, off = (sum(f["signals"][0]["msg"] in bench_file(f["wavs"][0], f["station"], FT8DEC_APCHECK=v) for f in q) for v in ("1", "2"))
    ok = len(q) >= 8 and off - on <= 1 and on >= 0.8 * len(q)
    print(f"{'ok  ' if ok else 'FAIL'} replies from the station being worked at -23 dB: {on} of {len(q)} (without the check {off})")
    bad += not ok
# An early stage takes one of the DX station's possible messages (a8) only if no other comes close: on this slot the 47 stage made
# K5PTB JA2TKG +07 out of what was left of a strong station; the station was not on the air.
f = os.path.expanduser("~/ft8-bench/recordings/20m-ft8-day-agcoff/261229_160545.wav")
if os.path.exists(f):
    st = dict(his_call="JA2TKG", his_grid="OB06", progress=3, rx_hz=1153)
    on, off = (any("JA2TKG" in m for m in bench_file(f, st, FT8DEC_STAGES="1", FT8DEC_APCHECK=v)) for v in ("1", "2"))
    ok = not off and not on   # two checks drop it, each alone: the 90% limit of the early stages, and the better fit asked for when another message is close
    print(f"{'ok  ' if ok else 'FAIL'} early stages: the false K5PTB JA2TKG +07 is dropped, with and without the early limit")
    bad += not ok
# The final stage sends its decodes before its slow steps: the same decodes, none twice, and most of them well before the end.
import time
def timed(**env):
    p = subprocess.Popen([P], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=dict(os.environ, **env))
    p.stdin.write(H + cfg(mode="FT8", depth=3, mycall="K5PTB", mygrid="EM13", ft8_ap_on=True, multithreaded_ft8=False) + fr(1, pcm)); p.stdin.close()
    t = [(time.time(), json.loads(l)) for l in p.stdout]; p.wait()
    end = next(x for x, l in t if l["t"] == "decode_finished")
    return [(end - x, l["message"]) for x, l in t if l["t"] == "decode"]
soon, once = timed(FT8DEC_SOFAR="1"), timed(FT8DEC_SOFAR="0")
early = lambda r: sum(x > 0.1 for x, _ in r)
ok = sorted(m for _, m in soon) == sorted(m for _, m in once) and len({m for _, m in soon}) == len(soon) and early(soon) >= 0.8 * len(soon) and early(once) == 0
print(f"{'ok  ' if ok else 'FAIL'} decodes are sent before the slow last steps: {early(soon)} of {len(soon)} over 0.1 s before the end (at once: {early(once)} of {len(once)})")
bad += not ok
# The DX station working someone else: its messages are found with its call set, and not without following it; one digit for "ap".
if os.path.exists(data + "qso-FT8.json"):
    q = [f for f in json.load(open(data + "qso-FT8.json")) if f["signals"][0]["snr"] == -22 and f["signals"][0]["msg"].endswith("RR73")]
    def dxto(f, v):   # the operator is W1AW here, so the message to K5PTB is one to a third station
        st = f["station"]
        out = subprocess.run([P], input=H + cfg(mode="FT8", depth=3, mycall="W1AW", mygrid="FN31", his_call=st["his_call"], his_grid=st["his_grid"], qso_progress_state=1,
                             rxfreq=st["rx_hz"], ft8_ap_on=True) + fr(1, wave.open(f["wavs"][0]).readframes(180000)), capture_output=True, env=dict(os.environ, FT8DEC_DXTRACK=v)).stdout.decode()
        return [l for l in map(json.loads, out.splitlines()) if l["t"] == "decode" and l["message"] == f["signals"][0]["msg"]]
    on, off = ([x for f in q for x in dxto(f, v)] for v in ("1", "0"))
    ok = len(on) > len(off) and all(0 <= x["ap"] <= 9 for x in on) and any(x["ap"] == 9 for x in on)
    print(f"{'ok  ' if ok else 'FAIL'} the DX station's RR73 to someone else at -22 dB: {len(on)} of {len(q)} (without following it {len(off)})")
    bad += not ok
# A weak message of the DX station to someone else must not be read as one to me: a8 did on these two (W1AW UB1CCL +29, W1AW JA1SKG +03).
held = os.path.expanduser("~/ft8-bench/data/check-full/qso-FT8.json")
if os.path.exists(held):
    q = [f for f in json.load(open(held)) if f["wavs"][0].endswith(("-24_27.wav", "-22_17.wav"))]
    def mine(f, my):
        st = f["station"]
        out = subprocess.run([P], input=H + cfg(mode="FT8", depth=3, mycall=my, mygrid="FN31", his_call=st["his_call"], his_grid=st["his_grid"], qso_progress_state=1,
                             rxfreq=st["rx_hz"], ft8_ap_on=True) + fr(1, wave.open(f["wavs"][0]).readframes(180000)), capture_output=True).stdout.decode()
        return [l["message"] for l in map(json.loads, out.splitlines()) if l["t"] == "decode" and l["message"].startswith(my + " ")]
    wrong, right = ([m for f in q for m in mine(f, my)] for my in ("W1AW", "K5PTB"))
    ok = not wrong and sorted(right) == sorted(f["signals"][0]["msg"] for f in q) == ["K5PTB JA1SKG -12", "K5PTB UB1CCL -02"]
    print(f"{'ok  ' if ok else 'FAIL'} the DX station's messages to someone else are not read as replies to me: {wrong} (to the right station: {right})")
    bad += not ok
# Two stations on one frequency at different times (WSJT-Z's idea): a second start time is tried on each frequency.
f = data + "inject-FT8/261229_162800_-8_28.wav"
if os.path.exists(f):
    on, off = ("CQ CT2HUU ID72" in bench_file(f, FT8DEC_DT2=v) for v in ("1", "0"))
    ok = on and not off
    print(f"{'ok  ' if ok else 'FAIL'} a second start time on each frequency: a -8 dB signal under another found, and not without it")
    bad += not ok
# Live audio, as AetherSDR streams it: a discontinuity and a label at each period's start, small frames, the stages at
# 41, 47 and 50 half-symbols (FT4: 21). After each stage's audio the test waits for `busy` false, as real time would
# give the decoder time; so no stage is skipped and the result does not depend on the machine's speed.
import threading, queue
ft4rec = sorted(glob.glob(os.path.expanduser("~/ft8-bench/recordings/20m-ft4-agcoff/*.wav")))[0]
ft4pcm = wave.open(ft4rec).readframes(90000)
def live(slots, mode="FT8", cut=None):
    audio, stops = (pcm, [41, 47, 50]) if mode == "FT8" else (ft4pcm, [21])
    p = subprocess.Popen([P], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    got, q = [], queue.Queue()
    def read():
        for l in p.stdout:
            x = json.loads(l); got.append(x); q.put(x)
    t = threading.Thread(target=read, daemon=True); t.start()
    def send(b): p.stdin.write(b); p.stdin.flush()
    def idle():   # a decoder that never says it is idle fails the checks below: no decodes come back
        while True:
            x = q.get(timeout=60)
            if x["t"] == "busy" and x["busy"] is False: return
    send(H)
    for i, s in enumerate(slots):
        send(fr(2, b'{"t":"discontinuity"}') + cfg(mode=mode, depth=3, live_audio=True, busy_events=True, utc=s))
        n = len(audio) // 2 if cut is None or i < len(slots) - 1 else cut
        for k in range(0, n, 1152):
            e = min(n, k + 1152)
            send(fr(1, audio[2 * k: 2 * e]))
            if any(k < h * 3456 <= e for h in stops):
                try: idle()
                except queue.Empty:
                    p.kill(); p.wait(); return []
    send(fr(2, b'{"t":"discontinuity"}') + fr(2, b'{"t":"halt"}'))
    p.stdin.close(); p.wait(timeout=120); t.join(timeout=10)
    return got
out = live(["01:00:00", "01:00:15", "01:00:30"])
dec = [l for l in out if l["t"] == "decode"]
fin = [l["period_end"] for l in out if l["t"] == "decode_finished"]
busy = [l for l in out if l["t"] == "busy"]
keys = [(l["time"], l["message"].replace("<", "").replace(">", "")) for l in dec]
ready = out[0] if out else {}
for what, ok in [("live: ready says live_audio", ready.get("live_audio") is True),
                 ("live: one decode_finished a period", fin == ["010000", "010015", "010030"]),
                 ("live: no message twice in a period", len(keys) == len(set(keys)) and len(dec) > 0),
                 ("live: every period decodes at 41 first, and only at 41, 47 and 50",
                  {l["pass"] for l in dec} <= {41, 47, 50} and all(next(l["pass"] for l in dec if l["time"] == f) == 41 for f in fin)),
                 ("live: no stage skipped when the decoder has time", not any(l["t"] == "pass_skipped" for l in out)),
                 ("live: busy lines end false", busy and busy[-1]["busy"] is False),
                 ("live: busy true names the period and stage", all(b.get("period_end") and b.get("nzhsym") in (41, 47, 50) for b in busy if b["busy"]))]:
    print(f"{'ok  ' if ok else 'FAIL'} {what}")
    bad += not ok
# a period cut short before its final (monitoring stopped): its early decodes stand, it sends no decode_finished
out = live(["01:00:00", "01:00:15"], cut=150000)
fin = [l["period_end"] for l in out if l["t"] == "decode_finished"]
early = [l for l in out if l["t"] == "decode" and l["time"] == "010015"]
ok = fin == ["010000"] and early and all(l["pass"] in (41, 47) for l in early)
print(f"{'ok  ' if ok else 'FAIL'} live: a period cut before its final sends its early decodes and no decode_finished ({fin}, {len(early)} early)")
bad += not ok
out = live(["01:00:00", "01:00:07"], mode="FT4")
dec = [l for l in out if l["t"] == "decode"]
fin = [l["period_end"] for l in out if l["t"] == "decode_finished"]
ok = fin == ["010000", "010007"] and dec and {l["pass"] for l in dec} == {21}
print(f"{'ok  ' if ok else 'FAIL'} live FT4: one stage at 21 a period ({fin}, {len(dec)} decodes)")
bad += not ok
sys.exit(1 if bad else 0)
