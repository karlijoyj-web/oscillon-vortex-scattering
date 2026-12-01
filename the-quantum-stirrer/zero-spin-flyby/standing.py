"""Prepare and track the even mirror mixture in the published fast flyby."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STIR = HERE.parent
TABLE = STIR / "fast-spin-table"
sys.path.insert(0, str(TABLE))
from experiment import (Native, Reference, XI, displacement, energy_audit, fft_k2,
                        fluid_ground, imprint, locate, moments, moving_meter,
                        scalar_energy, step_track, windings)
from flyby import boosted
from rowfft import RowFFT


CASES = {"plus": (1, "wound"), "minus": (-1, "wound"),
         "west-erased": (1, "erased"), "east-erased": (-1, "erased"),
         "plus-off": (1, "off"), "minus-off": (-1, "off")}
ARCHIVED = {"base": STIR / "flyby/tracks/v20-right.npz",
            "fine": STIR / "six-flyby-spins/refinement/launches/v20-right.npz",
            "wide": TABLE / "return-run/launches/v20-right-wide.npz"}


def mirror_x(a, dx, center=0.):
    return np.roll(a[:, ::-1], round(2 * center / dx), axis=1)


def wound_fluid(amp, axis, length, winding):
    x, y = np.meshgrid(axis, axis)
    z = imprint(amp if winding == 1 else amp[:, ::-1], x+8.1, y, length, XI, far=-48+8.1, y0=.17)
    return z if winding == 1 else z[:, ::-1].copy()


def prepare(mesh, mixing, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    source = STIR / "inputs" / (mesh + ".npz")
    with np.load(source, allow_pickle=False) as state:
        f, p, length = state["phi"], state["pi"], float(state["L"])
    dx = length / len(f)
    with np.load(ARCHIVED[mesh], allow_pickle=False) as old:
        archive_f, archive_p = old["phi"], old["pi"]
    if mixing == "before":
        f, p = ((a + mirror_x(a, dx)) / 2 for a in (f, p))
        f, p = boosted(f, p, dx, .20)
        f, p = (np.roll(a, (round(-36 / dx), round(8 / dx)), axis=(0, 1)) for a in (f, p))
    elif mixing == "after":
        f, p = ((a + mirror_x(a, dx, 8)) / 2 for a in (archive_f, archive_p))
    else:
        f, p = archive_f, archive_p
    parity = max(float(np.max(abs(a - mirror_x(a, dx, 8)))) for a in (f, p))
    energy = scalar_energy(f, p, dx)
    native_energy = scalar_energy(archive_f, archive_p, dx)
    d_x = (np.roll(f, -1, 1) - np.roll(f, 1, 1)) / (2 * dx)
    d_y = (np.roll(f, -1, 0) - np.roll(f, 1, 0)) / (2 * dx)
    velocity = -np.sum(p * (d_x + 1j * d_y)) / energy.sum()
    if (mixing != "original" and parity > 1.e-11) or abs(velocity - .20j) > .01:
        raise ValueError(f"prepared launch has parity error {parity} and P/E {velocity}")
    amp, residual, _ = fluid_ground(f, fft_k2(len(f), length), .05, .05)
    meta = dict(mesh=mesh, mixing=mixing, dx=dx, L=length, rest_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                original_launch_sha256=hashlib.sha256(ARCHIVED[mesh].read_bytes()).hexdigest(),
                parity_error=parity, energy_fraction=float(energy.sum()/native_energy.sum()),
                px_over_e=velocity.real, py_over_e=velocity.imag, ground_residual=residual)
    with destination.open("xb") as out:
        np.savez_compressed(out, phi=f, pi=p, amp=amp, meta=json.dumps(meta, sort_keys=True))
    print(mesh, mixing, "P_y/E", velocity.imag, "energy fraction", meta["energy_fraction"], flush=True)


def evolve(launch, case, dest, backend, limit, first_exit):
    with np.load(launch, allow_pickle=False) as s:
        f, p, amp = s["phi"], s["pi"], s["amp"]
        meta = json.loads(s["meta"].item())
    dx, length = meta["dx"], meta["L"]
    dt = .0125 if dx == .25 else .05
    n = len(f)
    axis = (np.arange(n) + .5 - n/2) * dx
    winding, mode = CASES[case]
    gp = 0. if mode == "off" else .05
    # Reflect the dipole about the near core while keeping the bar on the right.
    z = wound_fluid(amp,axis,length,winding)
    density = abs(z)**2
    if mode == "erased":
        z = abs(z).astype(complex)
    density_error = float(np.max(abs(abs(z)**2-density)))
    raw, confirmed = windings(z, dx, XI)
    core, far, center = .17j, complex(-48*winding,.17), complex(8.,-36.)
    if mode == "erased":
        assert not raw and density_error < 2.e-15
    else:
        assert len(raw) == len(confirmed) == 2
        for charge, expected in ((winding, core),(-winding, far)):
            cell, = [v for v in confirmed if v[0] == charge]
            position, ok = locate(z, cell, dx)
            assert ok and abs(position-expected) < .03
    meta.update(case=case, backend=backend, dt=dt, near_charge=winding if mode!="erased" else 0,
                partner_x=far.real, density_sha256=hashlib.sha256(np.ascontiguousarray(density)).hexdigest(),
                density_erasure_error=density_error, launch_sha256=hashlib.sha256(launch.read_bytes()).hexdigest())
    re, im = z.real.copy(), z.imag.copy()
    k2 = fft_k2(n, length)
    k = abs(2*np.pi*np.fft.fftfreq(n,dx))
    high = np.maximum(k[None,:],k[:,None])>.7*np.pi/dx
    solver = {"native":Native, "rows":RowFFT, "portable":Reference}[backend](n,dx,dt,.05,gp)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() or dest.with_suffix(".json").exists():
        raise FileExistsError(dest)
    partial = dest.with_suffix(".partial")
    entered = False
    stop = limit
    try:
        with partial.open("x",newline="") as out:
            for t in range(limit+1):
                center, _ = moving_meter(f,p,axis,center,length,dx)
                wave = re + 1j*im
                raw, confirmed = windings(wave,dx,XI)
                ok = True
                if mode != "erased":
                    near, near_ok = step_track(wave,raw,core,winding,length,dx)
                    partner, far_ok = step_track(wave,raw,far,-winding,length,dx)
                    ok = near_ok and far_ok and len(raw)==2
                    if np.isfinite(near): core=near
                    if np.isfinite(partner): far=partner
                else:
                    ok = len(raw)==0
                delta = center-core
                partner_distance = np.hypot(displacement((center-far).real,length),
                                            displacement((center-far).imag,length))
                valid = ok and partner_distance>=16 and max(abs(delta.real),abs(delta.imag))<length/2
                r = abs(delta)
                value = moments(f,p,re,im,axis,center,length,dx,gp)
                row = dict(t=t,x=center.real,y=center.imag,vx=core.real if mode!="erased" else np.nan,
                           vy=core.imag if mode!="erased" else np.nan,fx=far.real if mode!="erased" else np.nan,
                           fy=far.imag if mode!="erased" else np.nan,r=r,d_far=partner_distance,
                           valid=int(valid),cores=len(raw),confirmed=len(confirmed))
                for key in ("J16","J28","J36","E28","Px28","Py28","fluidJ28","T28","Eqx28","Eqy28","EI28"):
                    row[key]=value[key]
                row["H"]=row["N"]=row["high_k"]=np.nan
                if t%10==0 or t==stop or not valid:
                    row["H"],row["high_k"],row["N"] = energy_audit(f,p,wave,dx,k2,high,gp)
                if t==0:
                    if meta["mixing"]!="original" and max(abs(value[k]) for k in ("J16","J28","J36"))>1.e-9:
                        raise ValueError("standing source carried initial intrinsic angular momentum")
                    writer=csv.DictWriter(out,fieldnames=row,lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                if t%50==0:out.flush()
                if r<=10:entered=True
                if entered and r>(15 if first_exit else 30):stop=min(stop,t+12)
                if t>=stop or not valid:break
                solver.step(f,p,re,im,round(1/dt))
    finally:
        solver.close()
    with dest.with_suffix(".json").open("x") as out:
        json.dump(meta,out,indent=2);out.write("\n")
    partial.rename(dest)
    print(dest,t,flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    prep=commands.add_parser("prepare")
    prep.add_argument("mesh",choices=("base","fine","wide"))
    prep.add_argument("mixing",choices=("before","after","original"))
    prep.add_argument("output",type=Path)
    run=commands.add_parser("run")
    run.add_argument("launch",type=Path)
    run.add_argument("case",choices=CASES)
    run.add_argument("output",type=Path)
    run.add_argument("--backend",choices=("native","rows","portable"),default="native")
    run.add_argument("--limit",type=int,default=1400)
    run.add_argument("--first-exit",action="store_true")
    a=parser.parse_args()
    if a.command=="prepare":prepare(a.mesh,a.mixing,a.output)
    else:evolve(a.launch,a.case,a.output,a.backend,a.limit,a.first_exit)
