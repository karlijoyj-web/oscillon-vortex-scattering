"""Score the fast spin table on the original, unwrapped first-encounter branch."""
import argparse
import json
from pathlib import Path

import numpy as np
from experiment import HERE, ROWS, ZEROS, OFFS
from measure import longest_turn


def interp(a, key, t):
    return float(np.interp(t,a["t"],a[key]))


def direction(incoming,outgoing):
    if min(abs(incoming),abs(outgoing))<1e-7:
        return None
    return float(np.degrees(np.angle(outgoing*incoming.conjugate())))


def chord(a,t,relative=False):
    def pos(time):
        z=complex(interp(a,"x",time),interp(a,"y",time))
        if relative: z-=complex(interp(a,"vx",time),interp(a,"vy",time))
        return z
    return (pos(t+10)-pos(t-10))/20


def crossing(a, radius, first, until=None):
    r=a["r"]
    candidates=np.arange(1,len(r))
    idx=np.flatnonzero((candidates>=first)&(candidates<(len(r) if until is None else until))&
                       (r[:-1]<radius)&(r[1:]>=radius))
    if not len(idx): return None
    lo=int(idx[0]);hi=lo+1
    t=float(a["t"][lo]+(radius-r[lo])/(r[hi]-r[lo])*(a["t"][hi]-a["t"][lo]))
    wound=bool(np.isfinite(a["vx"][0]))
    kin={k:interp(a,k,t) for k in ("J16","J28","J36","fluidJ28","x","y")}
    kin.update(t=t,ledger_t=int(a["t"][hi]),lab_deg=None,relative_deg=None,P_deg=None)
    if t+10<=a["t"][-1] and t>=10 and a["t"][-1]>=20:
        kin["lab_deg"]=direction(chord(a,10),chord(a,t))
        if wound: kin["relative_deg"]=direction(chord(a,10,True),chord(a,t,True))
        pin=complex(a["Px28"][0],a["Py28"][0])
        pout=complex(np.mean(a["Px28"][(a["t"]>=t-5)&(a["t"]<=t+5)]),np.mean(a["Py28"][(a["t"]>=t-5)&(a["t"]<=t+5)]))
        kin["P_deg"]=direction(pin,pout)
    return kin


def track(path):
    a=np.genfromtxt(path,delimiter=",",names=True)
    if not np.array_equal(a["t"],np.arange(len(a))) or not np.isfinite(a["J28"]).all():
        raise ValueError(f"incomplete {path}")
    return a


def encounters(a,dx,control_time):
    if not np.isfinite(a["vx"][0]): return []
    z=a["x"]+1j*a["y"]-a["vx"]-1j*a["vy"]
    r=abs(z);t=a["t"]
    resolved=(r>dx)&(a["core_ok"]==1)&(a["cores"]==2)
    results=[]
    start=0
    while start<len(t):
        hits=np.flatnonzero(r[start:]<=10)
        if not len(hits):break
        lo=start+int(hits[0])
        exits=np.flatnonzero(r[lo:]>15)
        hi=lo+int(exits[0]) if len(exits) else len(t)
        sl=slice(lo,hi)
        turn=longest_turn(t[sl],z[sl],resolved[sl])
        qualifies=None
        if hi-1-lo>=600 and abs(turn[0])>=1:
            for end in range(lo+600,hi):
                obs=slice(lo,end+1)
                if (control_time is not None and control_time<=t[end] and
                    min(a["E28"][:end+1])/a["E28"][0]>=.75 and
                    abs(longest_turn(t[obs],z[obs],resolved[obs])[0])>=1):
                    qualifies=int(t[end]);break
        results.append(dict(entry=int(t[lo]),exit=int(t[hi]) if hi<len(t) else None,
                            last=int(t[hi-1]),qualification=qualifies,dwell=int(t[hi-1]-t[lo]),
                            turns=turn[0],turn_interval=turn[1:],min_r=float(min(r[sl])),max_r=float(max(r[sl])),
                            Jmin=float(min(a["J28"][sl])),Jmax=float(max(a["J28"][sl]))))
        start=hi
    return results


def score(path,off_path=None):
    all_t=track(path)
    a=all_t[all_t["valid"]==1]
    meta=json.loads(path.with_suffix(".json").read_text())
    q=meta["near_charge"]
    r=a["r"];t=a["t"]
    enters=np.flatnonzero(r<=10)
    entry=int(enters[0]) if len(enters) else None
    exits=np.flatnonzero(r[entry:]>15) if entry is not None else []
    leave=entry+int(exits[0]) if len(exits) else None
    stop=leave if leave is not None else len(a)
    closest=int(np.argmin(r[:stop]))
    turn=(0.,None,None)
    if entry is not None and q:
        z=a["x"]+1j*a["y"]-a["vx"]-1j*a["vy"]
        sel=slice(entry,stop)
        turn=longest_turn(t[sel],z[sel],(r[sel]>meta["dx"])&(a["core_ok"][sel]>0)&(a["cores"][sel]==2))
    dwell=int(t[stop-1]-t[entry]) if entry is not None else 0
    energy_floor=float(min(a["E28"][:stop]/a["E28"][0]))
    reentries=np.flatnonzero(r[leave:]<=10) if leave is not None else []
    next_entry=leave+int(reentries[0]) if len(reentries) else len(a)
    departures={}
    for radius in (15,20,25,30):
        departures[str(radius)]=crossing(a,radius,leave if leave is not None else closest,next_entry)
    if not q: case_status="site transit" if departures["25"] else "site unresolved"
    elif entry is None: case_status="miss" if departures["25"] else "unresolved"
    elif dwell>=600 and abs(turn[0])>=1 and energy_floor>=.75:
        case_status="capture candidate"
        if off_path is not None and off_path.is_file():
            dc=score(off_path)["out"]["20"]
            if dc is not None and dc["t"]<=t[stop-1]:
                case_status="capture" if leave is None else "capture then release"
    elif leave is not None: case_status="first-pass flythrough"
    else: case_status="close at cutoff"
    switches=[]
    j=a["J28"]
    for i in np.flatnonzero(j[:-1]*j[1:]<0):
        switches.append(float(t[i]-j[i]/(j[i+1]-j[i])*(t[i+1]-t[i])))
    # The nearest approach is defined within the first 15-unit encounter.
    out25=departures["25"];out30=departures["30"]
    control_time=None
    if off_path is not None and off_path.is_file():
        oa=track(off_path);oa=oa[oa["valid"]==1]
        off20=crossing(oa,20,int(np.argmin(oa["r"])))
        if off20:control_time=off20["t"]
    visits=encounters(a,meta["dx"],control_time)
    shell=None
    if out25:
        lo=out25["ledger_t"]; hi=out30["ledger_t"] if out30 else next_entry-1
        shell_j=j[lo:hi+1][r[lo:hi+1]>=25]
        if len(shell_j):
            vals=np.r_[out25["J28"],shell_j]
            shell=dict(min=float(min(vals)),max=float(max(vals)),
                       zero_crossings=sum(out25["t"]<=s<=(out30["t"] if out30 else hi) and
                                          25<=interp(a,"r",s)<=30 for s in switches))
    end=int((out30 or out25)["ledger_t"]) if out30 or out25 else len(a)-1
    integ=lambda key:float(np.trapezoid(a[key][:end+1],t[:end+1]))
    H=a["H"][np.isfinite(a["H"])];N=a["N"][np.isfinite(a["N"])]
    apex=leave+int(np.argmax(r[leave:next_entry])) if leave is not None else None
    return dict(status=case_status,charge=q,entry=entry,exit=leave,dwell=dwell,turns=turn[0],
                closest=float(r[closest]),t_closest=int(t[closest]),valid_to=int(t[-1]),end=int(all_t["t"][-1]),
                max_r_after=float(r[apex]) if apex is not None else None,
                apex_t=apex,apex_J=float(j[apex]) if apex is not None else None,
                next_entry=next_entry if next_entry<len(a) else None,
                min_energy_fraction=energy_floor,H_drift=float(max(abs(H/H[0]-1))),N_drift=float(max(abs(N/N[0]-1))),
                cores_min=int(min(a["cores"])),cores_max=int(max(a["cores"])),confirmed_min=int(min(a["confirmed"])),
                J0=float(j[0]),J_last=float(j[-1]),switches=switches,out=departures,shell=shell,visits=visits,
                spectral_check=dict(t=end,bar=integ("T28"),fluid=integ("Tfluid_spec")),
                initial_core_vy=(float((a["vy"][10]-a["vy"][0])/10) if q and len(a)>10 else None))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,default=HERE/"runs")
    parser.add_argument("--fine",type=Path,default=HERE/"refined/fine")
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    result={}
    for mesh in ("base","fine"):
        rows={}
        for case in ROWS+ZEROS+("mirror",)+OFFS:
            folder=args.fine if mesh=="fine" else args.root/mesh
            path=folder/(case+".csv")
            if not path.is_file(): continue
            d=score(path,folder/(case+"-off.csv") if case in ROWS else None)
            rows[case]=d
            event=d["out"]["25"]
            print(mesh,case,d["status"],"at 25:",None if event is None else
                  tuple(None if event[k] is None else round(event[k],3) for k in ("t","J28","lab_deg","relative_deg")),
                  "at 30:",round(d["out"]["30"]["J28"],3) if d["out"]["30"] else None)
        result[mesh]=rows
    if args.out: args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
