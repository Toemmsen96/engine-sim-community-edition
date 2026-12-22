#!/usr/bin/env python3
"""Renders engines with the waveguide pipes and with the Euler pipes, and says where the waveguide goes wrong.

For each engine: full and part throttle pulls from 30% to 97% of the redline, throttle blips with lift-offs,
and the torque at three speeds at full throttle. It finds
  - lines: tones that hold their pitch while the revs move (a whistle), which the Euler pipes don't have;
  - clicks: sharp spikes above 3 kHz, more of them than in the Euler pipes;
  - the level in each octave band against the Euler pipes;
  - the torque and the air per cycle against the Euler pipes;
  - invalid numbers in the pipes, and engines that fail.
The Euler renders don't change with the waveguide, so they are kept in --reference and made only once.

    python3 tools/pipe_sweep.py --app build/engine-sim-app --out sweep [--reference sweep/euler]
        [--fluid-steps 2] [--jobs 16] [--quick] engine.mr ...

Needs numpy and scipy. Writes report.md and report.json in --out.
"""

import argparse
import concurrent.futures
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.io import wavfile
from scipy.ndimage import median_filter
from scipy.signal import butter, sosfilt, stft

SPEEDS = (0.4, 0.65, 0.9)          # of the redline, for the torque
BANDS = (63, 125, 250, 500, 1000, 2000, 4000, 8000)
STEMS = ("exhaust", "engine-bay")


def run(app, engine, folder, scene, pipes, fluid_steps, seconds, extra=()):
    folder.mkdir(parents=True, exist_ok=True)
    log = folder / "log.txt"
    if (folder / "done").exists():
        return log.read_text()
    command = [app, "--render", scene, "--seconds", str(seconds), "--gain", "0.25", "--pipes", pipes, "--report",
               "--threads", "1", "--out", str(folder), *extra]
    if pipes == "waveguide":
        command += ["--fluid-steps", str(fluid_steps)]
    command.append(str(engine))
    result = subprocess.run(command, capture_output=True, text=True)
    text = result.stderr + f"\nexit {result.returncode}\n"
    log.write_text(text)
    (folder / "done").touch()
    return text


def report_of(text):
    m = re.search(r"report: (\d+) rpm, torque ([-\d.]+) N m, air ([-\d.]+) mg per cycle, ([\d.]+) s per second "
                  r"of sound, redline (\d+) rpm", text)
    if not m:
        return None
    return dict(rpm=float(m[1]), torque=float(m[2]), air=float(m[3]), cost=float(m[4]), redline=float(m[5]))


def problems_of(text):
    return dict(invalid=text.count("no number"), failed=not re.search(r"\nexit 0\n", text),
                unstable="unstable" in text)


def read(path):
    rate, a = wavfile.read(path)
    a = a.astype(np.float64)
    if a.ndim > 1:
        a = a.mean(axis=1)
    return rate, a / 32768.0


def wav(folder, stem):
    found = sorted(folder.glob(f"*-{stem}.wav"))
    return found[0] if found else None


def lines(rate, a, settle=9500):
    """Tones that hold their pitch over at least a quarter of a pull, with how far they stand out (dB)."""
    f, t, z = stft(a, rate, nperseg=4096, noverlap=2048)
    db = 20 * np.log10(np.abs(z) + 1e-12)
    out = db - median_filter(db, size=(31, 1))
    peaks = (out > 15) & (db > db.max() - 90)
    # A peak counts in its bin and the next ones, so that a line between two bins counts once.
    near = peaks | np.roll(peaks, 1, axis=0) | np.roll(peaks, -1, axis=0)
    share = near.mean(axis=1)
    found = []
    for i in np.argsort(-share):
        if share[i] < 0.25 or f[i] < 200:
            continue
        if any(abs(f[i] - g) < 2.5 * (f[1] - f[0]) for g, _ in found):
            continue
        found.append((float(f[i]), float(np.median(out[i][near[i]]))))
        if len(found) == 12:
            break
    return [dict(hz=round(h), stands_out=round(s, 1), settle=h > settle) for h, s in sorted(found)]


def band_levels(rate, a):
    spectrum = np.abs(np.fft.rfft(a * np.hanning(len(a)))) ** 2
    f = np.fft.rfftfreq(len(a), 1 / rate)
    return [float(10 * np.log10(spectrum[(f >= b / 2 ** 0.5) & (f < b * 2 ** 0.5)].sum() + 1e-30)) for b in BANDS]


def clicks(rate, a):
    """Spikes above 3 kHz a second: samples more than 8 times the typical size there over 50 ms around."""
    high = sosfilt(butter(4, 3000, "highpass", fs=rate, output="sos"), a)
    block = int(0.05 * rate)
    n = len(high) // block
    if n == 0:
        return 0.0
    blocks = np.abs(high[: n * block]).reshape(n, block)
    typical = np.median(blocks, axis=1, keepdims=True) + 1e-9
    spikes = (blocks > 8 * typical).any(axis=1)
    return float(spikes.sum() / (n * 0.05))


def analyse(folder):
    result = {}
    for stem in STEMS:
        path = wav(folder, stem)
        if path is None:
            continue
        rate, a = read(path)
        result[stem] = dict(lines=lines(rate, a), bands=band_levels(rate, a), clicks=clicks(rate, a))
    return result


def jobs_for(engine, root, pipes, fluid_steps, redline, quick):
    name = engine.stem
    seconds = 3 if quick else 6
    out = [
        ("pull-full", "pull", seconds, ["--throttle", "1"]),
        ("pull-part", "pull", seconds, ["--throttle", "0.3"]),
        ("revs", "revs", 2 if quick else 4, []),
    ]
    for s in SPEEDS:
        out.append((f"steady-{round(100 * s)}", "steady", 1, ["--throttle", "1", "--rpm", str(round(s * redline))]))
    return [(tag, root / name / tag, scene, pipes, fluid_steps, seconds_, extra)
            for tag, scene, seconds_, extra in out]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--app", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--reference")
    p.add_argument("--fluid-steps", type=int, default=2)
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    p.add_argument("--quick", action="store_true")
    p.add_argument("engines", nargs="+")
    args = p.parse_args()

    app = str(Path(args.app).resolve())
    out = Path(args.out)
    reference = Path(args.reference) if args.reference else out / "euler"
    engines = [Path(e).resolve() for e in args.engines]

    # The redline of each, from a short render without pipes.
    redlines = {}
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        probes = {e: pool.submit(run, app, e, out / "probe" / e.stem, "steady", "lumped", 2, 0.1) for e in engines}
        for e, f in probes.items():
            r = report_of(f.result())
            if r is None:
                print(f"{e.stem}: does not render, left out", file=sys.stderr)
                continue
            redlines[e] = r["redline"]

    work = []
    for e, redline in redlines.items():
        work += [(e, "waveguide", *j) for j in jobs_for(e, out / "waveguide", "waveguide", args.fluid_steps, redline, args.quick)]
        work += [(e, "euler", *j) for j in jobs_for(e, reference, "euler", args.fluid_steps, redline, args.quick)]
    # The slow Euler renders first, so that the end isn't waiting for one.
    work.sort(key=lambda w: w[1] != "euler")

    texts = {}
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(run, app, e, folder, scene, pipes, fs, seconds, extra): (e, model, tag, folder)
                   for e, model, tag, folder, scene, pipes, fs, seconds, extra in work}
        for i, f in enumerate(concurrent.futures.as_completed(futures), 1):
            e, model, tag, folder = futures[f]
            texts[(e, model, tag)] = (f.result(), folder)
            print(f"[{i}/{len(futures)}] {e.stem} {model} {tag}", file=sys.stderr)

    results = []
    for e in redlines:
        entry = dict(engine=e.stem, path=str(e), redline=redlines[e], flags=[], scenes={})
        for tag in ("pull-full", "pull-part", "revs", *[f"steady-{round(100 * s)}" for s in SPEEDS]):
            scene = {}
            for model in ("waveguide", "euler"):
                text, folder = texts[(e, model, tag)]
                scene[model] = dict(report=report_of(text), problems=problems_of(text),
                                    sound=analyse(folder) if not tag.startswith("steady") else {})
            entry["scenes"][tag] = scene
        flag(entry)
        results.append(entry)

    out.mkdir(parents=True, exist_ok=True)
    (out / "report.json").write_text(json.dumps(results, indent=1))
    (out / "report.md").write_text(markdown(results, args.fluid_steps))
    print(out / "report.md")


def flag(entry):
    flags = entry["flags"]
    for tag, scene in entry["scenes"].items():
        w, r = scene["waveguide"], scene["euler"]
        if w["problems"]["failed"] or w["problems"]["unstable"]:
            flags.append(f"{tag}: fails")
        if w["problems"]["invalid"]:
            flags.append(f"{tag}: {w['problems']['invalid']} invalid numbers")
        if tag.startswith("steady") and w["report"] and r["report"] and abs(r["report"]["torque"]) > 1:
            d = 100 * (w["report"]["torque"] / r["report"]["torque"] - 1)
            if abs(d) > 5:
                flags.append(f"{tag}: torque {d:+.0f}%")
        for stem in STEMS:
            ws, rs = w["sound"].get(stem), r["sound"].get(stem)
            if not ws or not rs:
                continue
            for line in ws["lines"]:
                theirs = any(abs(line["hz"] - x["hz"]) < 0.015 * line["hz"] for x in rs["lines"])
                if not theirs and line["stands_out"] > 20:
                    kind = "settling line" if line["settle"] else "line"
                    flags.append(f"{tag} {stem}: {kind} at {line['hz']} Hz, +{line['stands_out']:.0f} dB")
            if ws["clicks"] > 2 * rs["clicks"] + 1:
                flags.append(f"{tag} {stem}: {ws['clicks']:.0f} clicks/s (Euler {rs['clicks']:.0f})")
            for b, x, y in zip(BANDS, ws["bands"], rs["bands"]):
                if b <= 4000 and x - y > 6:
                    flags.append(f"{tag} {stem}: {b} Hz band {x - y:+.0f} dB")


def markdown(results, fluid_steps):
    rows = [f"# Waveguide against Euler, {fluid_steps} gas steps", "",
            "| Engine | Torque at 40/65/90% of redline | Cost (s per s) | 2 k / 4 k band, exhaust (dB) | Flags |",
            "|---|---|---|---|---|"]
    for e in results:
        torques, costs = [], []
        for s in SPEEDS:
            scene = e["scenes"][f"steady-{round(100 * s)}"]
            w, r = scene["waveguide"]["report"], scene["euler"]["report"]
            if w and r and abs(r["torque"]) > 1:
                torques.append(f"{100 * (w['torque'] / r['torque'] - 1):+.0f}%")
                costs.append(w["cost"])
            else:
                torques.append("-")
        bands = "-"
        pull = e["scenes"]["pull-full"]
        ws, rs = pull["waveguide"]["sound"].get("exhaust"), pull["euler"]["sound"].get("exhaust")
        if ws and rs:
            bands = " / ".join(f"{ws['bands'][i] - rs['bands'][i]:+.0f}" for i in (5, 6))
        cost = f"{max(costs):.2f}" if costs else "-"
        flags = "<br>".join(e["flags"]) if e["flags"] else "none"
        rows.append(f"| {e['engine']} | {' '.join(torques)} | {cost} | {bands} | {flags} |")
    return "\n".join(rows) + "\n"


if __name__ == "__main__":
    main()
