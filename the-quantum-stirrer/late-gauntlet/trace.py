"""Follow all bars and signed vortex partners in Neon's launches with the independent solver."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STIR = HERE.parent
sys.path[:0] = [str(STIR / "fast-spin-table"), str(STIR / "flyby"), str(STIR)]
from flyby import boosted, step_track
from follow import displacement, energy_audit
from rowfft import RowFFT
from stir import Reference, fft_k2, fluid_ground, imprint, windings


def boost_cache(cache, length, dx, speed, spin):
    cache.mkdir(parents=True, exist_ok=True)
    key = cache / f"boost-L{length}-dx{dx}-v{speed}-s{spin}.npz"
    if not key.exists():
        name = "wide" if dx == .5 else "fine"
        with np.load(STIR / "inputs" / (name + ".npz")) as source:
            f, p = source["phi"], source["pi"]
            if not np.isclose(float(source["L"]) / len(f), dx):
                raise ValueError("Rest field spacing mismatch")
        pad = (round(length / dx) - len(f)) // 2
        if pad:
            f, p = np.pad(f, pad), np.pad(p, pad)
        if spin == "ccw":
            f, p = f[::-1], p[::-1]
        f, p = boosted(f, p, dx, speed)
        partial = key.with_suffix(f".{os.getpid()}.npz")
        np.savez_compressed(partial, phi=f, pi=p)
        os.replace(partial, key)
    with np.load(key) as saved:
        return saved["phi"], saved["pi"]


def release(args):
    length, dx = args.length, args.dx
    bars = []
    if args.case == "mid1":
        bars.append((12., -60., .28, "cw"))
        pairs = [(1, 0., -24., -128.), (-1, -15., 26., 113.)]
    else:
        if args.case in ("cw", "ccw", "presence"):
            x = 12. if args.case == "presence" else 14.
            bars.append((x, -12., .32, "cw" if args.case == "cw" else "ccw"))
        if args.case != "bare":
            bars.append((args.lane, -84., .20, "cw"))
        separation = length / 2 if args.partner is None else args.partner
        pairs = [(1, args.site[0], args.site[1], args.site[0] - separation)]

    n = round(length / dx)
    axis = (np.arange(n) + .5 - n / 2) * dx
    f = np.zeros((n, n))
    p = np.zeros_like(f)
    for x, y, speed, spin in bars:
        if not np.allclose(np.rint([y / dx, x / dx]) * dx, [y, x]):
            raise ValueError("Bar launch is between lattice sites")
        shift = (round(y / dx), round(x / dx))
        fb, pb = boost_cache(args.cache, length, dx, speed, spin)
        f += np.roll(fb, shift, (0, 1))
        p += np.roll(pb, shift, (0, 1))

    k2 = fft_k2(n, length)
    amp, residual, _ = fluid_ground(f, k2, .05, .05)
    z = amp.astype(complex)
    cores = []
    for q, x, y, partner_x in pairs:
        pair = imprint(1., axis[None, :] + 8.1 - x, axis[:, None], length,
                       np.sqrt(10.), far=partner_x + 8.1 - x, y0=y)
        z *= pair if q == 1 else pair.conj()
        cores.extend([(q, complex(x, y)), (-q, complex(partner_x, y))])
    z /= np.sqrt(np.mean(abs(z) ** 2))
    if args.mode == "erased":
        z = abs(z).astype(complex)
    return f, p, z, axis, k2, bars, cores, residual


def bar_meter(f, p, axis, previous, length, dx, radius):
    rx, ry = (displacement(axis - x, length) for x in (previous.real, previous.imag))
    ix, iy = np.flatnonzero(abs(rx) < radius + 5), np.flatnonzero(abs(ry) < radius + 5)
    ix0 = np.ix_(iy, ix)
    field, velocity = f[ix0], p[ix0]
    n = len(f)
    right, left = (f[np.ix_(iy, (ix + k) % n)] for k in (1, -1))
    up, down = (f[np.ix_((iy + k) % n, ix)] for k in (1, -1))
    s = field * field
    energy = .5 * velocity**2 + s * (.5 + s * (-.25 + .18 * s))
    for neighbor in (left, right, up, down):
        energy += (neighbor - field)**2 / (4 * dx**2)
    momentum = -velocity * ((right - left) + 1j * (up - down)) / (2 * dx)
    z = rx[ix][None, :] + 1j * ry[iy][:, None]
    shift = 0j
    for _ in range(2):
        mask = abs(z - shift) < radius
        shift = np.sum(z[mask] * energy[mask]) / energy[mask].sum()
    if abs(shift) > 4.5:
        raise ValueError(f"Centroid moved beyond measurement patch: {shift}")
    center = previous + shift
    z = z - shift
    mask = abs(z) < radius
    m20 = abs(z) < 20.
    inside = energy[mask].sum()
    v = momentum[mask].sum() / inside
    spin = dx**2 * (z[m20].conj() * momentum[m20]).imag.sum()
    quadrupole = (energy[m20] * z[m20]**2).sum()
    inertia = (energy[m20] * abs(z[m20])**2).sum()
    return center, dict(x=center.real, y=center.imag, E=inside*dx**2,
                        Ecore=energy[abs(z)<16].sum()*dx**2, vx=v.real, vy=v.imag,
                        L20=spin, alpha2=abs(quadrupole)/inertia,
                        theta=.5*np.angle(quadrupole))


def run(args):
    args.out.parent.mkdir(parents=True, exist_ok=True)
    partial = args.out.with_suffix(".partial")
    if args.out.exists() or partial.exists():
        raise FileExistsError(args.out)
    f, p, z, axis, k2, bars, cores, residual = release(args)
    dt = args.dt if args.dt else (.05 if args.dx == .5 else .0125)
    steps = round(args.sample / dt)
    if not np.isclose(steps * dt, args.sample) or args.end % args.sample:
        raise ValueError("Output cadence must be an integer number of steps")
    centers = [complex(x, y) for x, y, _, _ in bars]
    core_positions = [pos for _, pos in cores]
    radius = 28.8 if args.case == "mid1" else 22.
    g = 0. if args.mode == "off" else .05
    if args.portable and (args.metal or args.threads):
        raise ValueError("Choose a single backend")
    backend = Reference if args.portable else RowFFT
    if args.metal:
        from metal_step import MetalStep
        backend = MetalStep
    if args.threads and args.cpu_after is None:
        from parallel_step import ParallelStep
        backend = ParallelStep
    if args.cpu_after is not None and (not args.metal or not args.threads or
                                       args.cpu_after % args.sample or not 0 < args.cpu_after < args.end):
        raise ValueError("A handoff needs Metal, CPU threads, and an internal sample time")
    extra = [args.threads] if args.threads and args.cpu_after is None else []
    solver = backend(len(f), args.dx, dt, .05, g, *extra)
    re, im = z.real.copy(), z.imag.copy()
    k = abs(2*np.pi*np.fft.fftfreq(len(f), args.dx))
    high = np.maximum(k[:, None], k[None, :]) > .7*np.pi/args.dx
    meta = dict(case=args.case, length=args.length, dx=args.dx, dt=dt, end=args.end,
                sample=args.sample, engine=backend.__name__, bars=bars, mode=args.mode,
                cores=[(q,pos.real,pos.imag) for q,pos in cores], radius=radius,
                preparation_residual=residual, cpu_after=args.cpu_after, threads=args.threads)
    try:
        with partial.open("x", newline="") as stream:
            for t in range(0, args.end + 1, args.sample):
                wave = re + 1j*im
                raw, confirmed = windings(wave, args.dx, np.sqrt(10.))
                row = dict(t=t, cores=len(raw), confirmed=len(confirmed),
                           net_charge=sum(q for q, _, _ in raw))
                for i, center in enumerate(centers):
                    centers[i], meter = bar_meter(f, p, axis, center, args.length, args.dx, radius)
                    row.update({f"b{i}_{k}": v for k, v in meter.items()})
                for i, (q, site) in enumerate(cores):
                    pos, ok = step_track(wave, raw, core_positions[i], q, args.length, args.dx)
                    if np.isfinite(pos):
                        core_positions[i] = pos
                    else:
                        pos = site if args.mode == "erased" else pos
                    row.update({f"c{i}_x": pos.real, f"c{i}_y": pos.imag, f"c{i}_ok": int(ok)})
                H = N = hk = np.nan
                if t % 50 == 0 or t == args.end:
                    H, hk, N = energy_audit(f, p, wave, args.dx, k2, high, g)
                row.update(H=H, N=N, high_k=hk)
                if t == 0:
                    writer = csv.DictWriter(stream, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                if t % 50 == 0:
                    stream.flush()
                if t < args.end:
                    if t == args.cpu_after:
                        from parallel_step import ParallelStep
                        solver.close()
                        solver = ParallelStep(len(f), args.dx, dt, .05, g, args.threads)
                        meta["engine"] = f"MetalStep then ParallelStep at {t}"
                    solver.step(f, p, re, im, steps)
    finally:
        solver.close()
    if not all(np.isfinite(a).all() for a in (f,p,re,im)):
        raise ValueError("Nonfinite final fields")
    args.out.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    partial.rename(args.out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case", choices=["mid1", "cw", "ccw", "presence", "absent", "bare"])
    ap.add_argument("out", type=Path)
    ap.add_argument("--length", type=int, default=256)
    ap.add_argument("--dx", type=float, choices=[.5, .25], default=.5)
    ap.add_argument("--dt", type=float)
    ap.add_argument("--end", type=int, default=3000)
    ap.add_argument("--sample", type=int, default=5)
    ap.add_argument("--site", type=float, nargs=2, default=[0., 24.])
    ap.add_argument("--partner", type=float, help="Positive distance to the left-hand partner")
    ap.add_argument("--lane", type=float, default=-1.5)
    ap.add_argument("--mode", choices=["on", "off", "erased"], default="on")
    ap.add_argument("--metal", action="store_true")
    ap.add_argument("--portable", action="store_true", help="Use the original NumPy/SciPy double step")
    ap.add_argument("--threads", type=int, help="Use the CPU's parallel double backend")
    ap.add_argument("--cpu-after", type=int, help="Continue in double from this Metal sample")
    ap.add_argument("--cache", type=Path, required=True)
    run(ap.parse_args())
