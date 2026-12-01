"""Score the previously sealed spin ranges at independently located first exits."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from standing import HERE, TABLE
from table_score import crossing, track


RANGES = {"plus": (12.,21.), "minus": (-2.,2.)}


def measurement(path):
    meta=json.loads(path.with_suffix(".json").read_text())
    full=track(path)
    a=full[full["valid"].astype(bool)]
    assert len(a) and np.array_equal(a["t"],np.arange(len(a)))
    r=a["r"]
    entry_idx=np.flatnonzero(r<=10)
    entry=int(entry_idx[0]) if len(entry_idx) else None
    left=np.flatnonzero(r[entry:]>15) if entry is not None else []
    leave=entry+int(left[0]) if len(left) else None
    back=np.flatnonzero(r[leave:]<=10) if leave is not None else []
    second=leave+int(back[0]) if len(back) else None
    out={str(v):crossing(a,v,leave,second) if leave is not None else None for v in (15,25,30)}
    events=out["15"]
    pre=a[:leave] if leave is not None else a
    low=int(np.argmin(pre["J28"]));high=int(np.argmax(a["J28"]))
    case=meta["case"]
    lo,hi=RANGES.get(case,(None,None))
    result=None if events is None or lo is None else bool(lo<=events["J28"]<=hi)
    h=a["H"][np.isfinite(a["H"])];n=a["N"][np.isfinite(a["N"])]
    fld=["J16","J28","J36"]
    initial={k:float(a[k][0]) for k in fld}
    drift_h=float(max(abs(h/h[0]-1)));drift_n=float(max(abs(n/n[0]-1)))
    if meta["mixing"]!="original":
        assert max(map(abs,initial.values()))<1.e-9
    assert drift_h<.002 and drift_n<1.e-8
    assert np.all(a["cores"]==(2 if meta["near_charge"] else 0))
    if case.endswith("off"):
        assert np.max(abs(a["J28"]))<1.e-8
    return dict(mixing=meta["mixing"],mesh=meta["mesh"],case=case,engine=meta["backend"],charge=meta["near_charge"],
                entry=entry,exit=leave,reentry=second,valid_to=int(a["t"][-1]),ended_at=int(full["t"][-1]),
                E0=float(a["E28"][0]),min_core_energy_ratio=float(min(a["E28"])/a["E28"][0]),
                initial=initial,range=[lo,hi] if lo is not None else None,in_range=result,out=out,
                first_closest=float(np.min(r[:leave] if leave is not None else r)),
                minimum_before_first_exit={"t":int(pre["t"][low]),"J28":float(pre["J28"][low])},
                maximum_on_clean_track={"t":int(a["t"][high]),"J28":float(a["J28"][high])},
                last_r=float(r[-1]),peak_abs_spin=float(max(abs(a["J28"]))),
                H_drift=drift_h,N_drift=drift_n,py_over_e=meta["py_over_e"],
                energy_fraction=meta["energy_fraction"],density_hash=meta["density_sha256"],
                erasure_error=meta["density_erasure_error"],full_initial_parity_error=meta["parity_error"])


def compare(p,q):
    a,b=track(p),track(q)
    size=min(len(a),len(b))
    return dict(through=size-1,**{k:float(max(abs(a[k][:size]-b[k][:size])))
                for k in ("x","y","vx","vy","r","J28","E28")})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    groups={"base":("plus","minus","west-erased","east-erased","plus-off","minus-off"),
            "fine":("plus","minus","west-erased","east-erased"),
            "wide":("plus","minus"),"after":("plus","minus"),
            "original":("plus",),"independent":("plus","minus")}
    records={name:{case:measurement(HERE/"runs"/name/(case+".csv")) for case in cases}
             for name,cases in groups.items()}
    previous=json.loads((TABLE/"scores.json").read_text())
    reference={grid:{case:previous[grid][case]["out"]["15"]["J28"]
                      for case in ("cw-plus","ccw-plus","cw-minus","ccw-minus")} for grid in ("base","fine")}
    checks={}
    for grid in ("base","fine"):
        for on,zero in (("plus","west-erased"),("minus","east-erased")):
            assert records[grid][on]["density_hash"]==records[grid][zero]["density_hash"]
            assert records[grid][zero]["erasure_error"]<2.e-15
    for case in ("plus","minus"):
        check=compare(HERE/"runs/base"/(case+".csv"),HERE/"runs/independent"/(case+".csv"))
        assert all(v<1.e-7 for k,v in check.items() if k!="through")
        checks["portable_"+case]=check
    benchmark=compare(HERE/"runs/original/plus.csv",TABLE/"runs/base/cw-plus.csv")
    assert all(v<1.e-7 for k,v in benchmark.items() if k!="through")
    checks["archived_rotating_launch"]=benchmark
    data=dict(sealed_source="0a646c4e",preparation_call="cf31bc82",runs=records,rotating_reference=reference,
              trajectory_checks=checks)
    (args.out/"scores.json").write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")
    rows=[]
    for tag,cases in records.items():
        for case,s in cases.items():
            for rad,e in s["out"].items():
                row=dict(group=tag,case=case,radius=rad,reached=e is not None,
                         t=e["t"] if e else None,J16=e["J16"] if e else None,J28=e["J28"] if e else None,
                         J36=e["J36"] if e else None,lab_deg=e["lab_deg"] if e else None,
                         inside_called_range=s["in_range"] if rad=="15" and tag in ("base","fine") else None)
                rows.append(row)
            e=s["out"]["15"]
            print(tag,case, "J at 15",round(e["J28"],6) if e else "unreached",
                  "at T",round(e["t"],3) if e else None)
    with (args.out/"readouts.csv").open("w",newline="") as fd:
        writer=csv.DictWriter(fd,fieldnames=rows[0],lineterminator="\n");writer.writeheader();writer.writerows(rows)


if __name__=="__main__":main()
