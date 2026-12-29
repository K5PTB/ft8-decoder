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
sys.exit(1 if bad else 0)
