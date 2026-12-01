"""Collect the release, control, convergence and independent position checks."""
import argparse
import json
from pathlib import Path
import numpy as np

from batch import GEOMETRIES,label
from measure import analyze,coordinates,departing_control,first_pass,load,verdict


def change(a,b):
    if len(a)!=len(b) or not np.array_equal(a["t"],b["t"]):
        raise ValueError("Mismatched time coordinates")
    c,v,_=coordinates(a)
    cb,vb,_=coordinates(b)
    return dict(through=int(a["t"][-1]),max_bar_shift=float(max(abs(c-cb))),
                max_core_shift=float(max(abs(v-vb))),max_total_energy_shift=float(np.nanmax(abs(a["H"]-b["H"]))))


def brightness_centers(frame_file,on):
    with np.load(frame_file) as f:
        coords=f["x"][None,:]+1j*f["y"][:,None]
        ts=f["t"]
        indices = np.searchsorted(on["t"],ts)
        if not np.array_equal(on["t"][indices],ts) or not np.array_equal(ts,np.arange(0,1401,10)):
            raise ValueError("Film timing disagrees with the measurement log")
        _,v,_=coordinates(on[indices])
        use=ts>=250
        cores=v[use]
        energies=f["energy"][use]
        result={}
        for frac in (.25,.45,.65,None):
            centers=[]
            for field in energies:
                threshold=np.quantile(field,.75) if frac is None else frac*field.max()
                mask=field>=threshold
                weights=field[mask]
                centers.append((weights*coords[mask]).sum()/weights.sum())
            z=np.asarray(centers)-cores
            turns=np.angle(z[1:]*z[:-1].conj()).sum()/(2*np.pi)
            name="brightest_quarter_of_sampled_pixels" if frac is None else str(frac)
            result[name]=dict(turns=float(turns),r_min=float(min(abs(z))),r_max=float(max(abs(z))))
        return result


def release_evidence(here,out):
    data={}
    for p in sorted([*here.glob("tracks/*.npz"),*here.glob("checks/*-v11-right.npz")]):
        with np.load(p) as s:
            data[p.stem]=json.loads(s["meta"].item())
    if len(data)!=8:
        raise ValueError("Expected six base and two resolution launches")
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def audit(here):
    tr=here/"tracks";ck=here/"checks"
    base=analyze(tr)
    on=load(tr/"v11-right-on.csv")
    off=load(tr/"v11-right-off.csv")
    outcome=dict(cases=base,refinements={})
    for mesh,length,dx,control_end in [("fine",128,.25,510),("wide",256,.5,600)]:
        high=load(ck/f"{mesh}-v11-right-on.csv")
        ctrl=load(ck/f"{mesh}-v11-right-off.csv")
        if high["t"][-1]!=1400 or ctrl["t"][-1]!=control_end:
            raise ValueError(f"Incomplete {mesh} experiment")
        outcome["refinements"][mesh]=verdict(high,ctrl,dx,length)
        outcome["refinements"][mesh]["coarse_difference"]=change(on,high)
    short=load(ck/"v11-right-reference.csv")
    half=load(ck/"v11-right-halfdt.csv")
    outcome["portable"]=change(on[:len(short)],short)
    outcome["half_dt"]=change(on[:len(half)],half)
    if short["t"][-1]!=20 or half["t"][-1]!=400:
        raise ValueError("Incomplete integration checks")
    outcome["film_track_exact"]=(tr/"v11-right-on.csv").read_bytes()==(ck/"film-primary.csv").read_bytes()
    outcome["brightness_centers"]=brightness_centers(ck/"film-frames.npz",on)
    outcome["controls"]={}
    for v,b in GEOMETRIES:
        key=label(v,b)
        data=load(tr/(key+"-off.csv"))
        info=first_pass(data,.5,128)
        early=data["t"]<=50
        outcome["controls"][key]=dict(max_relative_energy=info["max_relative_energy"],
            max_relative_norm=info["max_relative_norm"],raw_pair_all=info["raw_pair_all"],
            release_velocities={q:float(np.polyfit(data["t"][early],data[q][early],1)[0]) for q in ("x","y","vx","vy")})
    sham=load(tr/"v11-right-erased.csv")
    if len(sham)!=len(on):
        raise ValueError("Incomplete erased control")
    outcome["phase_erased"]=dict(max_raw_cores=int(sham["cores"].max()),
             final_bar=[float(sham["x"][-1]),float(sham["y"][-1])],
             max_relative_energy=float(np.nanmax(abs(sham["H"]/sham["H"][0]-1))),
             max_relative_norm=float(np.nanmax(abs(sham["N"]/sham["N"][0]-1))))
    outcome["primary_positions"]={}
    for key,a in [("coupled",on),("off",off),("phase_erased",sham)]:
        c,v,_=coordinates(a)
        outcome["primary_positions"][key]={}
        for t in (0,246,300,388,600,850,1400):
            j=t//2
            row=dict(bar=[float(c[j].real),float(c[j].imag)])
            if np.isfinite(v[j]):
                row.update(vortex=[float(v[j].real),float(v[j].imag)],distance=float(abs(v[j]-c[j])))
            outcome["primary_positions"][key][str(t)]=row
    return outcome


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parent)
    p.add_argument("--launch-record",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.launch_record:
        release_evidence(args.root,args.launch_record)
    if args.out:
        result=audit(args.root)
        args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
