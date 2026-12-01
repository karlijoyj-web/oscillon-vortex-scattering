"""Prepare a genuinely translating bar and measure its first encounter with a drifting vortex."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
from stir import Native, Reference, fft_k2, fluid_ground, imprint, lap, windings
from follow import displacement, energy_audit, moving_meter

XI = np.sqrt(10.0)


def acceleration(f, dx):
    s = f * f
    return lap(f, dx) + f * (-1 + s * (1 - 1.08 * s))


def boosted(f0, p0, dx, speed):
    """Sample the rest solution at t' = −γvy and y' = γy on the lab t=0 slice."""
    n = len(f0)
    gamma = 1 / np.sqrt(1 - speed**2)
    ys = (np.arange(n) + .5 - n / 2) * dx
    f_lab = np.zeros_like(f0)
    p_lab = np.zeros_like(p0)
    for sign in (-1, 1):
        f, p = f0.copy(), p0.copy()
        acc = acceleration(f, dx)
        last = 0.
        for j in np.argsort(abs(ys)):
            y = ys[j]
            t = -gamma * speed * y
            if np.sign(t) != sign:
                continue
            if gamma * abs(y) > 54 + abs(t):
                break
            steps = max(1, int(np.ceil(abs(t - last) / .04)))
            h = (t - last) / steps
            for _ in range(steps):
                p += .5 * h * acc
                f += h * p
                acc = acceleration(f, dx)
                p += .5 * h * acc
            last = t
            index = gamma * y / dx + (n - 1) / 2
            i = int(np.floor(index))
            u = index - i
            rows = (i + np.arange(-1, 3)) % n
            # Cubic interpolation and its spatial derivative at the same event.
            weights = np.array([-u*(u-1)*(u-2), 3*(u+1)*(u-1)*(u-2),
                                -3*(u+1)*u*(u-2), (u+1)*u*(u-1)]) / 6
            deriv = np.array([-3*u*u+6*u-2, 9*u*u-12*u-3,
                              -9*u*u+6*u+6, 3*u*u-1]) / (6*dx)
            f_lab[j] = weights @ f[rows]
            p_lab[j] = gamma * (weights @ p[rows] - speed * (deriv @ f[rows]))
    return f_lab, p_lab


def scalar_energy(f, p, dx):
    s = f*f
    e = .5*p*p + s*(.5+s*(-.25+.18*s))
    for ax in (0, 1):
        for side in (-1, 1):
            e += (np.roll(f, side, ax)-f)**2 / (4*dx*dx)
    return e


def make_launch(mesh, speed, offset, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    source = PARENT / "inputs" / (mesh + ".npz")
    with np.load(source, allow_pickle=False) as state:
        f0, p0, length = state["phi"], state["pi"], float(state["L"])
    n = len(f0)
    dx = length/n
    y0 = -36.
    a = (np.arange(n) + .5 - n/2)*dx
    x, y = np.meshgrid(a, a)
    f, p = boosted(f0, p0, dx, speed)
    shift = np.rint([y0/dx, offset/dx]).astype(int)
    if not np.allclose(shift*dx, [y0, offset]):
        raise ValueError("Translated center must land on the launch lattice")
    f, p = (np.roll(m, shift, axis=(0,1)) for m in (f,p))
    amp, residual, _ = fluid_ground(f, fft_k2(n, length), .05, .05)
    z = imprint(amp, x+8.1, y, length, XI, far=-48+8.1, y0=.17)
    energy = scalar_energy(f, p, dx)
    dy_f = (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dx)
    dx_f = (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dx)
    launch_velocity = -np.sum(p*dy_f)/energy.sum()
    near_fraction = energy[np.hypot(x,y-.17)<XI].sum()/energy.sum()
    midpoint = np.unravel_index(np.argmin((x-offset/2)**2+(y-(y0+.17)/2)**2),f.shape)
    raw, verified = windings(z, dx, XI)
    meta = dict(mesh=mesh, L=length, dx=dx, offset=offset, speed=speed, y0=y0,
                scalar_energy=float(energy.sum()*dx**2), px_over_E=float(-np.sum(p*dx_f)/energy.sum()),
                py_over_E=float(launch_velocity), core_overlap=float(near_fraction),
                midpoint_density=float(abs(z[midpoint])**2), initial_distance=float(np.hypot(offset,y0-.17)),
                core_positions=raw, verified=verified, preparation_residual=residual,
                archive_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    if abs(launch_velocity-speed)>.01 or near_fraction>1e-4 or len(verified)!=2:
        raise ValueError(f"Separated launch failed its audit: {meta}")
    with dest.open("xb") as out:
        np.savez_compressed(out,phi=f,pi=p,psi=z,meta=json.dumps(meta))
    print(dest.stem, "P_y/E", round(launch_velocity,5), "overlap", "%.2g"%near_fraction,
          "gap density",round(meta["midpoint_density"],4),flush=True)


def locate(z, cell, dx):
    """Find the joint zero of real and imaginary bilinear interpolants inside its winding cell."""
    _, x, y = cell
    n = len(z)
    i, j = (round(q/dx) + n//2-1 for q in (x,y))
    corner = z[j%n,i%n]
    b, c = z[j%n,(i+1)%n]-corner, z[(j+1)%n,i%n]-corner
    d = z[(j+1)%n,(i+1)%n]-corner-b-c
    u = v = .5
    for _ in range(8):
        value = corner+b*u+c*v+d*u*v
        if abs(value)<1e-11:
            break
        du, dv = b+d*v, c+d*u
        det = du.real*dv.imag-du.imag*dv.real
        if abs(det)<1e-15:
            break
        u -= (value.real*dv.imag-value.imag*dv.real)/det
        v -= (du.real*value.imag-du.imag*value.real)/det
    ok = min(u,v)>=-1e-6 and max(u,v)<=1+1e-6 and abs(corner+b*u+c*v+d*u*v)<1e-8
    if not ok:
        return complex(x,y), False
    return complex(x+dx*(u-.5),y+dx*(v-.5)), True


def step_track(z, raw, previous, sign, length, dx):
    options = [locate(z, cell, dx) for cell in raw if cell[0]==sign]
    if not options:
        return complex(np.nan,np.nan), False
    offsets = [(complex(displacement((pos-previous).real,length),
                        displacement((pos-previous).imag,length)),ok) for pos,ok in options]
    delta,ok = min(offsets,key=lambda pair: abs(pair[0]))
    return previous+delta,ok


def evolve(launch, dest, mode, dt, end, reference=False, film_frames=None):
    with np.load(launch, allow_pickle=False) as s:
        f,p,z = s["phi"],s["pi"],s["psi"]
        meta = json.loads(s["meta"].item())
    length,dx = meta["L"],meta["dx"]
    n = len(f)
    g = 0 if mode=="off" else .05
    if mode=="erased":
        z = abs(z).astype(complex)
    re,im = z.real.copy(),z.imag.copy()
    a = (np.arange(n)+.5-n/2)*dx
    center = complex(meta["offset"],meta["y0"])
    core,far = complex(0,.17),complex(-48,.17)
    frames = []
    if film_frames is not None:
        if film_frames.exists():
            raise FileExistsError(film_frames)
        # Fixed lab coordinates extended periodically below the native box edge.
        # Only the originally tagged core is identified in the film.
        xi = np.arange(round(-36/dx+n/2),round(36/dx+n/2))
        yi = np.arange(round(-72/dx+n/2),round(16/dx+n/2))
        movie_x = (xi+.5-n/2)*dx
        movie_y = (yi+.5-n/2)*dx
        crop = np.ix_(yi%n,xi%n)
    k2 = fft_k2(n,length)
    k = abs(2*np.pi*np.fft.fftfreq(n,dx))
    high = np.maximum(k[:,None],k[None,:])>.7*np.pi/dx
    rate = round(2/dt)
    if not np.isclose(rate*dt,2) or end%2 or dt*k2.max()/2>=np.pi:
        raise ValueError("Invalid sampling or free-fluid phase step")
    dest.parent.mkdir(parents=True,exist_ok=True)
    partial = dest.with_suffix(".partial")
    if dest.exists():
        raise FileExistsError(dest)
    engine = (Reference if reference else Native)(n,dx,dt,.05,g)
    try:
        with partial.open("x",newline="") as stream:
            for t in range(0,end+1,2):
                center,meter = moving_meter(f,p,a,center,length,dx)
                z = re+1j*im
                if film_frames is not None and t%10==0:
                    frames.append((t,(abs(z[crop])**2).astype("f4"),
                                   scalar_energy(f,p,dx)[crop].astype("f4")))
                raw,verified = windings(z,dx,XI)
                near,ok = step_track(z,raw,core,+1,length,dx)
                partner,ok_far = step_track(z,raw,far,-1,length,dx)
                if np.isfinite(near):
                    core = near
                if np.isfinite(partner):
                    far = partner
                row = dict(t=t,x=center.real,y=center.imag,Ebar=meter["E"],
                           vx=near.real,vy=near.imag,fx=partner.real,fy=partner.imag,
                           cores=len(raw),near_confirmed=int(any(c[0]==1 for c in verified)),
                           near_subcell=int(ok),far_subcell=int(ok_far))
                H=N=kh=np.nan
                if t%10==0 or t==end:
                    H,kh,N=energy_audit(f,p,z,dx,k2,high,g)
                row.update(H=H,N=N,high_k=kh)
                if t==0:
                    writer=csv.DictWriter(stream,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                if t%50==0:
                    stream.flush()
                if t%350==0:
                    print(dest.stem,t,flush=True)
                if t<end:
                    engine.step(f,p,re,im,rate)
    finally:
        engine.close()
    if not all(np.isfinite(q).all() for q in (f,p,re,im)):
        raise FloatingPointError("Nonfinite final fields")
    if film_frames is not None:
        times,rho,energy=zip(*frames)
        with film_frames.open("xb") as out:
            np.savez_compressed(out,t=times,x=movie_x,y=movie_y,rho=rho,energy=energy)
    partial.rename(dest)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    prep=sub.add_parser("prepare")
    prep.add_argument("mesh",choices=["base","wide","fine"])
    prep.add_argument("speed",type=float)
    prep.add_argument("offset",type=float)
    prep.add_argument("dest",type=Path)
    run=sub.add_parser("run")
    run.add_argument("launch",type=Path)
    run.add_argument("dest",type=Path)
    run.add_argument("mode",choices=["on","off","erased"])
    run.add_argument("--dt",type=float,default=.05)
    run.add_argument("--end",type=int,default=1400)
    run.add_argument("--reference",action="store_true")
    run.add_argument("--film-frames",type=Path)
    args=parser.parse_args()
    if args.command=="prepare":
        make_launch(args.mesh,args.speed,args.offset,args.dest)
    else:
        evolve(args.launch,args.dest,args.mode,args.dt,args.end,args.reference,args.film_frames)
