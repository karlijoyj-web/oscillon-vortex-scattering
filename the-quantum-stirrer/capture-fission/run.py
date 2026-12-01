"""Repeat the two fission-lane launches in the independent double-precision wave solver."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from islands import distance, measure

HERE = Path(__file__).resolve().parent
STIR = HERE.parent
sys.path[:0] = [str(STIR / "flyby"), str(STIR / "late-gauntlet"), str(STIR)]
from flyby import scalar_energy, step_track
from follow import energy_audit
from parallel_step import ParallelStep
from stir import Reference, fft_k2, fluid_ground, imprint, windings
from trace import boost_cache


def release(length, dx, spin, mode, cache):
    f, p = boost_cache(cache, length, dx, .28, spin)
    shift = (round(-36 / dx), round(10 / dx))
    f, p = np.roll(f, shift, (0, 1)), np.roll(p, shift, (0, 1))
    n = len(f)
    axis = (np.arange(n) + .5 - n / 2) * dx
    k2 = fft_k2(n, length)
    amp, residual, _ = fluid_ground(f, k2, .05, .05)
    pair = imprint(1., axis[None, :] + 8.1, axis[:, None], length,
                   np.sqrt(10.), far=8.1 - length / 2, y0=0.)
    wave = amp * pair
    wave /= np.sqrt(np.mean(abs(wave)**2))
    if mode == "erased":
        wave = abs(wave).astype(complex)
    return f, p, wave, axis, k2, residual


def averaged_frame(energy, dx):
    # One physical unit per pixel on both grids. The saved values are scalar energy density.
    binning = round(1 / dx)
    n = len(energy) // binning
    averaged = energy.reshape(n, binning, n, binning).mean(axis=(1, 3))
    return np.rint(np.minimum(averaged, 1.) * 65535).astype(np.uint16)


def run(args):
    length, dx = args.length, args.dx
    dt = .0125 if dx == .25 else .05
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    partial = out / "trace.partial"
    if partial.exists() or (out / "trace.csv").exists():
        raise FileExistsError(f"A trajectory already exists in {out}")
    if args.end <= 0 or args.end % 10:
        raise ValueError("End time must be a positive multiple of ten.")
    f, p, wave, axis, k2, residual = release(length, dx, args.spin, args.mode, args.cache)
    n = len(f)
    re, im = wave.real.copy(), wave.imag.copy()
    g = 0. if args.mode == "off" else .05
    stepper = (Reference(n, dx, dt, .05, g) if args.portable else
               ParallelStep(n, dx, dt, .05, g, args.threads))
    core = 0j
    partner = complex(-length / 2, 0)
    k = abs(2 * np.pi * np.fft.fftfreq(n, dx))
    high = np.maximum(k[:, None], k[None, :]) > .7 * np.pi / dx
    blank = dict.fromkeys(("x", "y", "E", "tight", "L", "alpha", "vx", "vy"), np.nan)
    frames, probes = [], []
    with partial.open("x", newline="") as stream:
        try:
            for t in range(0, args.end + 1, 10):
                z = re + 1j * im
                raw, contours = windings(z, dx, np.sqrt(10.))
                if args.mode != "erased":
                    core, ok1 = step_track(z, raw, core, 1, length, dx)
                    partner, ok2 = step_track(z, raw, partner, -1, length, dx)
                    if not np.isfinite([core, partner]).all():
                        raise ValueError(f"Lost a tagged vortex at {t}")
                else:
                    core = partner = complex(np.nan, np.nan)
                    ok1 = ok2 = False
                e = scalar_energy(f, p, dx)
                lumps, lower, upper = measure(e, f, p, axis, dx)
                H = N = hk = np.nan
                if t % 40 == 0 or t == args.end:
                    H, hk, N = energy_audit(f, p, z, dx, k2, high, g)
                row = dict(t=t, n=len(lumps), islands03=lower, islands08=upper,
                           cores=len(raw), net_charge=sum(c[0] for c in raw),
                           contours=len(contours), vx=core.real, vy=core.imag,
                           fx=partner.real, fy=partner.imag, roots_ok=int(ok1 and ok2),
                           E_scalar=e.sum() * dx**2, H=H, N=N, high_k=hk)
                for i in range(2):
                    lump = lumps[i] if i < len(lumps) else blank
                    row.update({f"d{i+1}_{name}": val for name, val in lump.items()})
                    row[f"d{i+1}_vortex"] = distance(complex(lump["x"], lump["y"]), core, length)
                row["separation"] = distance(complex(row["d1_x"], row["d1_y"]),
                                             complex(row["d2_x"], row["d2_y"]), length)
                if t == 0:
                    writer = csv.DictWriter(stream, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                if t % 50 == 0:
                    stream.flush()
                if args.frames:
                    frames.append(averaged_frame(e, dx))
                if t == args.end:
                    break
                if 960 <= t < 1000:
                    # Sample the signed scalar itself near each energy centroid over 40 time units.
                    for step in range(20):
                        xy = [[l["y"] + .5*step*l["vy"], l["x"] + .5*step*l["vx"]] for l in lumps]
                        coordinates = np.array(xy).T / dx + (n - 1) / 2
                        values = ndimage.map_coordinates(f, coordinates, order=1, mode="grid-wrap")
                        probes.append((t + .5*step, *values, *([np.nan] * (2 - len(lumps)))))
                        stepper.step(f, p, re, im, round(.5 / dt))
                else:
                    stepper.step(f, p, re, im, round(10 / dt))
        finally:
            stepper.close()
    if probes:
        np.savetxt(out / "probes.csv", probes, delimiter=",", header="t,phi1,phi2", comments="")
    if frames:
        np.savez_compressed(out / "frames.npz", energy=np.stack(frames), scale=65535,
                            t=np.arange(0, args.end + 1, 10), length=length)
    meta = dict(spin=args.spin, mode=args.mode, dx=dx, dt=dt, length=length, end=args.end,
                sample=10, prep_residual=residual, engine=type(stepper).__name__, threads=args.threads,
                bar=[10., -36.], speed=.28, target=[0., 0.], partner=[-length/2, 0.])
    (out / "release.json").write_text(json.dumps(meta, indent=2) + "\n")
    partial.rename(out / "trace.csv")
    print(out.name, "finished through", args.end, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spin", choices=["cw", "ccw"])
    parser.add_argument("--mode", choices=["on", "off", "erased"], default="on")
    parser.add_argument("--length", type=int, choices=[256, 512], default=256)
    parser.add_argument("--dx", type=float, choices=[.5, .25], default=.5)
    parser.add_argument("--end", type=int, default=1400)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--frames", action="store_true")
    parser.add_argument("--portable", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    run(parser.parse_args())
