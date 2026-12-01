"""Releases, original-core tracks and energy frames for the fast spin table."""
import argparse
import csv
import hashlib
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
from scipy import fft

HERE = Path(__file__).resolve().parent
STIR = HERE.parent
sys.path[:0] = [str(STIR/"flyby"), str(STIR/"body-spin"), str(STIR)]
from flyby import XI, locate, step_track, scalar_energy
from spin import read as moments
from stir import Native, Reference, fft_k2, fluid_ground, imprint, windings
from follow import displacement, energy_audit, moving_meter

ROWS = ("cw-plus", "ccw-plus", "cw-minus", "ccw-minus")
ZEROS = tuple(row+"-zero" for row in ROWS)
OFFS = tuple(row+"-off" for row in ROWS)
ALL = ROWS + ZEROS + ("mirror",) + OFFS


def release(case, mesh):
    mirror = case == "mirror"
    sources = {"base": STIR/"flyby/tracks/v20-right.npz",
               "fine": STIR/"six-flyby-spins/refinement/launches/v20-right.npz",
               "wide": HERE/"return-run/launches/v20-right-wide.npz",
               "widefine": HERE/"return-run/launches/v20-right-widefine.npz"}
    source = sources[mesh]
    with np.load(source, allow_pickle=False) as saved:
        f, p, archived = saved["phi"], saved["pi"], saved["psi"]
        meta = json.loads(saved["meta"].item())
    dx, length = meta["dx"], meta["L"]
    axis = (np.arange(len(f)) + .5 - len(f)/2)*dx
    x, y = np.meshgrid(axis, axis)
    ccw = case.startswith("ccw")
    negative = "-minus" in case
    if ccw:
        # Flip about x=+8, not about the core. Cell centers straddle x=0.
        cells = round(16/dx)
        f, p = (np.ascontiguousarray(np.roll(a[:, ::-1], cells, axis=1)) for a in (f,p))
    amp, residual, _ = fluid_ground(f, fft_k2(len(f),length), .05, .05)
    bg = amp[:, ::-1] if negative else amp
    z = imprint(bg, x+8.1, y, length, XI, far=-48+8.1, y0=.17)
    near_sign, far_x, impact = 1, -48., 8.
    baseline_error = None
    if not negative and not ccw:
        baseline_error = float(np.max(abs(z-archived)))
        if baseline_error > 2e-13:
            raise ValueError(f"published release mismatch {baseline_error}")
        z = archived.copy()
    if negative:
        z = np.ascontiguousarray(z[:, ::-1])
        near_sign, far_x = -1, 48.
    if mirror:
        f,p,z = (np.ascontiguousarray(a[:, ::-1]) for a in (f,p,z))
        near_sign, far_x, impact = -1, 48., -8.
    rho = abs(z)**2
    erased = case.endswith("-zero")
    if erased:
        z = abs(z).astype(complex)
    density_error = float(np.max(abs(abs(z)**2-rho)))
    raw, confirmed = windings(z, dx, XI)
    if density_error>2e-15 or len(confirmed)!=(0 if erased else 2):
        raise ValueError("density or dipole audit failed")
    if not erased:
        for sign, xx in [(near_sign,0),(-near_sign,far_x)]:
            selected, = [c for c in confirmed if c[0]==sign]
            if abs(locate(z,selected,dx)[0]-complex(xx,.17))>.03:
                raise ValueError("wrong signed core or partner")
    eng = scalar_energy(f,p,dx)
    grad = lambda ax: (np.roll(f,-1,ax)-np.roll(f,1,ax))/(2*dx)
    v0 = -np.sum(p*(grad(1)+1j*grad(0)))/eng.sum()
    overlap = float(eng[np.hypot(x,y-.17)<XI].sum()/eng.sum())
    if abs(v0.imag-.2)>.01 or abs(v0.real)>.01 or overlap>=1e-4:
        raise ValueError("invalid translational release")
    audit = dict(archive_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), archived_wave_error=baseline_error,
                 density_error=density_error, density_sha256=hashlib.sha256(np.ascontiguousarray(rho)).hexdigest(),
                 dx=dx, L=length, speed=meta["speed"], P_x_over_E=v0.real, P_y_over_E=v0.imag,
                 core_overlap=overlap, impact=impact, near_charge=0 if erased else near_sign,
                 far_x=far_x, ground_residual=residual, initial_raw=raw)
    return f,p,z,axis,audit


def fluid_torque(f, wave, rx, ry, mask, k, g, dx):
    potential = fft.fft2(g*f*f)
    gx = fft.ifft2(1j*k[None,:]*potential).real
    gy = fft.ifft2(1j*k[:,None]*potential).real
    return -dx**2*np.sum((abs(wave)**2*(rx*gy-ry*gx))[mask])


def geometry(energy, ax, center, length):
    rx = displacement(ax-center.real,length)[None,:]
    ry = displacement(ax-center.imag,length)[:,None]
    mask = rx**2+ry**2 < 28.8**2
    e = energy*mask
    ox,oy = np.sum(e*rx)/e.sum(), np.sum(e*ry)/e.sum()
    return rx-ox,ry-oy,mask,center+complex(ox,oy)


def run(job):
    case, mesh, root, limit, backend, stop_after_catch = job
    out = root/mesh
    out.mkdir(parents=True,exist_ok=True)
    dest = out/(case+".csv")
    if dest.exists():
        raise FileExistsError(dest)
    partial = dest.with_suffix(".partial")
    f,p,z,ax,a = release(case,mesh)
    dx,L = a["dx"],a["L"]
    dt = .0125 if mesh in ("fine","widefine") else .05
    g = 0 if case.endswith("-off") else .05
    charge = a["near_charge"]
    center = complex(a["impact"],-36.)
    core,far = .17j,complex(a["far_x"],.17)
    re,im = z.real.copy(),z.imag.copy()
    n = len(f)
    k = 2*np.pi*fft.fftfreq(n,dx)
    k2 = fft_k2(n,L)
    high = np.maximum(abs(k[:,None]),abs(k[None,:]))>.7*np.pi/dx
    if backend=="metal":
        from metal_step import MetalStep
        engine=MetalStep
    elif backend=="rows":
        from rowfft import RowFFT
        engine=RowFFT
    else:
        engine=Reference if backend=="portable" else Native
    solver = engine(n,dx,dt,.05,g)
    a["engine"]=engine.__name__
    store_frames = mesh=="base" and case in ROWS
    maps,edges,times = [],[],[]
    closest = 1e9
    reached30 = invalid = None
    visit_start=qualified=None
    visit=[]
    min_energy=float("inf")
    sample_steps = round(1/dt)
    try:
        with partial.open("x",newline="") as stream:
            for t in range(limit+1):
                center,meter = moving_meter(f,p,ax,center,L,dx)
                wave = re+1j*im
                raw,verified = windings(wave,dx,XI)
                ok = far_ok = False
                if charge:
                    near,ok=step_track(wave,raw,core,charge,L,dx)
                    partner,far_ok=step_track(wave,raw,far,-charge,L,dx)
                    if np.isfinite(near): core=near
                    if np.isfinite(partner): far=partner
                    delta=center-core
                    d_far = np.hypot(displacement(center.real-far.real,L),displacement(center.imag-far.imag,L))
                    bad = not(ok and far_ok) or len(raw)!=2 or max(abs(delta.real),abs(delta.imag))>=L/2 or d_far<16
                else:
                    # The original hole site is a fixed fiducial after phase erasure.
                    delta=center-.17j
                    d_far=np.hypot(displacement(center.real-a["far_x"],L),displacement(center.imag-.17,L))
                    bad=max(abs(delta.real),abs(delta.imag))>=L/2 or d_far<16
                r=abs(delta)
                if bad and invalid is None: invalid=t
                closest=min(closest,r)
                if closest<25 and r>=30 and reached30 is None and t and invalid is None: reached30=t
                values=moments(f,p,re,im,ax,center,L,dx,g)
                if t==0:initial_energy=values["E28"]
                min_energy=min(min_energy,values["E28"]/initial_energy)
                if stop_after_catch and charge and invalid is None and qualified is None:
                    if r>15:
                        visit_start=None
                        visit=[]
                    elif visit_start is None and r<=10:
                        visit_start=t
                    if visit_start is not None:
                        visit.append(delta)
                        if t-visit_start>=600 and min_energy>=.75:
                            from measure import longest_turn
                            zvisit=np.asarray(visit)
                            excursion=longest_turn(np.arange(visit_start,t+1),zvisit,abs(zvisit)>dx)
                            if abs(excursion[0])>=1:qualified=t
                energy=scalar_energy(f,p,dx)
                rx,ry,mask,origin=geometry(energy,ax,center,L)
                row=dict(t=t,x=center.real,y=center.imag,ox=origin.real,oy=origin.imag,
                         vx=core.real if charge else math.nan,vy=core.imag if charge else math.nan,
                         fx=far.real if charge else math.nan,fy=far.imag if charge else math.nan,
                         r=r,d_far=d_far,core_ok=int(ok),far_ok=int(far_ok),confirmed=len(verified),cores=len(raw),
                         valid=int(invalid is None))
                keys=("J16","J28","J36","fluidJ28","T28","Px28","Py28","E28","Eqx28","Eqy28","EI28")
                row.update({key:values[key] for key in keys})
                row["Tfluid_spec"] = fluid_torque(f,wave,rx,ry,mask,k,g,dx) if g else 0.
                row["H"]=row["N"]=row["high_k"]=math.nan
                if t%10==0 or t==limit:
                    row["H"],row["high_k"],row["N"]=energy_audit(f,p,wave,dx,k2,high,g)
                if t==0:
                    writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                    writer.writeheader()
                    a.update(dt=dt,J0=row["J28"],fluidJ0=row["fluidJ28"],E28=row["E28"])
                    (out/(case+".json")).write_text(json.dumps(a,indent=2)+"\n")
                writer.writerow(row)
                if store_frames and t%5==0 and invalid is None:
                    camera=(center+core)/2
                    offsets=np.arange(-64,64)
                    ix=round(camera.real/dx+n/2)+offsets
                    iy=round(camera.imag/dx+n/2)+offsets
                    maps.append(energy[np.ix_(iy%n,ix%n)].astype("f4"))
                    edges.append([(ix[0]-n/2)*dx,(ix[-1]+1-n/2)*dx,(iy[0]-n/2)*dx,(iy[-1]+1-n/2)*dx])
                    times.append(t)
                if t%100==0: stream.flush()
                if (t>=limit or (reached30 is not None and t>=reached30+12) or
                    (invalid is not None and t>=invalid+10) or (qualified is not None and t>=qualified+20)):
                    break
                solver.step(f,p,re,im,sample_steps)
    finally:
        solver.close()
    if store_frames:
        with (out/(case+"-frames.npz")).open("xb") as stream:
            np.savez_compressed(stream,t=times,energy=maps,bounds=edges)
    os.replace(partial,dest)
    print(mesh,case,"completed",t,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mesh",choices=["base","fine","wide","widefine"])
    ap.add_argument("cases",nargs="+",choices=ALL)
    ap.add_argument("--out",type=Path,default=HERE/"runs")
    ap.add_argument("--jobs",type=int,default=4)
    ap.add_argument("--limit",type=int,default=1400)
    ap.add_argument("--stop-after-catch",action="store_true")
    method=ap.add_mutually_exclusive_group()
    method.add_argument("--portable",dest="backend",action="store_const",const="portable")
    method.add_argument("--row-fft",dest="backend",action="store_const",const="rows")
    method.add_argument("--metal",dest="backend",action="store_const",const="metal")
    ap.set_defaults(backend="native")
    args=ap.parse_args()
    jobs=[(case,args.mesh,args.out,args.limit,args.backend,args.stop_after_catch) for case in args.cases]
    if args.jobs==1:
        for job in jobs: run(job)
    else:
        with ProcessPoolExecutor(args.jobs) as pool: list(pool.map(run,jobs))
