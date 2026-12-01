"""Evaluate first passages on the unwrapped branch of the initially seeded core."""
import argparse
import json
from pathlib import Path
import numpy as np

from batch import GEOMETRIES, label


def load(path):
    a = np.genfromtxt(path,delimiter=",",names=True)
    if a.ndim!=1 or not np.array_equal(a["t"],np.arange(len(a))*2):
        raise ValueError(f"Incomplete or unsorted trace: {path}")
    return a


def coordinates(a):
    return a["x"]+1j*a["y"], a["vx"]+1j*a["vy"], a["fx"]+1j*a["fy"]


def original_branch(a,length):
    bar,core,far = coordinates(a)
    z = bar-core
    delta = bar-far
    def image(x):
        return (x+length/2)%length-length/2
    ambiguous = ((abs(z.real)>=length/2) | (abs(z.imag)>=length/2) |
                 (np.hypot(image(delta.real),image(delta.imag))<16) | ~np.isfinite(z))
    cut = np.flatnonzero(ambiguous)
    stop = int(cut[0]) if cut.size else len(a)
    return z,stop


def longest_turn(t,z,valid):
    # Extrema of accumulated angle give the largest signed net excursion on one
    # uninterrupted resolved interval. A near-zero crossing starts a new interval.
    best = (0.,None,None)
    start = 0
    for k in range(1,len(z)+1):
        if k<len(z) and valid[k] and valid[k-1] and abs(np.angle(z[k]*z[k-1].conj()))<np.pi/2:
            continue
        if k-start>1 and valid[start]:
            u = np.unwrap(np.angle(z[start:k]))/(2*np.pi)
            i,j = sorted([int(np.argmin(u)),int(np.argmax(u))])
            candidate = (float(u[j]-u[i]), int(t[start+i]), int(t[start+j]))
            if abs(candidate[0])>abs(best[0]):
                best=candidate
        start=k
    return best


def first_pass(a,dx,length):
    t=a["t"]
    z,stop=original_branch(a,length)
    r=abs(z)
    if stop==0:
        raise ValueError("Ambiguous at release")
    enters=np.flatnonzero(r[:stop]<=10)
    start=int(enters[0]) if len(enters) else None
    leaves=np.flatnonzero(r[start:stop]>15) if start is not None else []
    exit_i=start+int(leaves[0]) if len(leaves) else None
    last=stop-1 if exit_i is None else exit_i-1
    closest=int(np.argmin(r[:last+1]))
    turn=(0.,None,None)
    if start is not None:
        sl=slice(start,last+1)
        turn=longest_turn(t[sl],z[sl],(r[sl]>dx)&(a["near_subcell"][sl]==1)&(a["cores"][sl]==2))
    r_observed=r[start:last+1] if start is not None else np.array([])
    return dict(entry=int(t[start]) if start is not None else None,
                exit=int(t[exit_i]) if exit_i is not None else None,
                restricted_at=int(t[stop]) if stop<len(t) else None,
                dwell=int(t[last]-t[start]) if start is not None else 0,
                closest=float(r[closest]),closest_at=int(t[closest]),
                window_end=int(t[last]),max_inside=float(r_observed.max()) if len(r_observed) else None,
                signed_turns=turn[0],turn_interval=list(turn[1:]),
                aperture_floor=float(np.min(a["Ebar"][:last+1]/a["Ebar"][0])),
                confirm_fraction=float(np.mean(a["near_confirmed"][:last+1])),
                separation_at_end=float(r[-1]) if np.isfinite(r[-1]) else None,
                final_time=int(t[-1]),raw_pair_all=bool(np.all(a["cores"]==2)),
                subcell_pair_all=bool(np.all(a["near_subcell"]*a["far_subcell"]==1)),
                max_relative_energy=float(np.nanmax(abs(a["H"]/a["H"][0]-1))),
                max_relative_norm=float(np.nanmax(abs(a["N"]/a["N"][0]-1))),
                max_high_k=float(np.nanmax(a["high_k"])))


def departing_control(a,length):
    z,stop=original_branch(a,length)
    r=abs(z)
    inside=np.flatnonzero(r[:stop]<20)
    if not len(inside):
        return dict(departs_at=None,closest=None)
    i=int(inside[0])
    leaves=np.flatnonzero(r[i:stop]>=20)
    j=i+int(leaves[0]) if len(leaves) else stop-1
    return dict(departs_at=int(a["t"][j]) if len(leaves) else None,
                closest=float(min(r[i:j+1])),closest_at=int(a["t"][i+np.argmin(r[i:j+1])]))


def verdict(on,off,dx,length):
    d=first_pass(on,dx,length)
    control=departing_control(off,length)
    d["off"]=control
    ok=d["raw_pair_all"] and d["max_relative_energy"]<.002 and d["max_relative_norm"]<1e-8
    caught=(d["dwell"]>=600 and abs(d["signed_turns"])>=1 and d["aperture_floor"]>=.75
            and control["departs_at"] is not None and control["departs_at"]<=d["window_end"])
    if not ok:
        tag="numerical check failed"
    elif caught:
        tag="capture with later release" if d["exit"] is not None else "orbital capture over the observed interval"
    elif d["entry"] is None:
        tag="miss"
    elif d["exit"] is not None:
        tag="flythrough"
    else:
        tag="close through the observation cutoff"
    return dict(verdict=tag,**d)


def analyze(root):
    cases={}
    for v,b in GEOMETRIES:
        key=label(v,b)
        on,off=[load(root/f"{key}-{mode}.csv") for mode in ("on","off")]
        if len(on)!=701 or len(off)!=701:
            raise ValueError(key)
        cases[key]=verdict(on,off,.5,128.)
    return cases


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    s=json.dumps(analyze(args.root),indent=2,allow_nan=False)+"\n"
    if args.out:
        args.out.write_text(s)
    else:
        print(s,end="")
