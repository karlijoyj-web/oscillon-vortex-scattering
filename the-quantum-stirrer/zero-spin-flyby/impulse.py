"""Use the original kick observer to measure the interaction through each 15-unit exit."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

from standing import HERE, CASES, scalar_energy, wound_fluid
from experiment import geometry
from ledger import Observer, weights, moving_aperture
from score_standing import measurement
from table_score import track


def record(case,destination):
    p=HERE/"runs/base"/(case+".csv")
    a=track(p)
    end=measurement(p)["out"]["15"]["ledger_t"]
    with np.load(HERE/"launches/base-before.npz",allow_pickle=False) as s:
        f,pi,amp=s["phi"],s["pi"],s["amp"];meta=json.loads(s["meta"].item())
    dx,L=meta["dx"],meta["L"]
    axis=(np.arange(len(f))+.5-len(f)/2)*dx
    z=wound_fluid(amp,axis,L,CASES[case][0])
    fields=(f,pi,z.real.copy(),z.imag.copy())
    def aperture(t):
        center=complex(a["x"][t],a["y"][t])
        _,_,_,origin=geometry(scalar_energy(f,pi,dx),axis,center,L)
        return dict(x=center.real,y=center.imag,ox=origin.real,oy=origin.imag)
    def pair(t):
        return np.array([a["J28"][t],a["fluidJ28"][t]])
    disk=aperture(0);lever=weights(axis,disk,L)
    observer=Observer(len(f),dx,.05,.05)
    sums=np.zeros((4,2));start=pair(0)
    destination.parent.mkdir(parents=True,exist_ok=True)
    if destination.exists():raise FileExistsError(destination)
    partial=destination.with_suffix(".partial")
    try:
        with partial.open("x",newline="") as fd:
            for t in range(1,end+1):
                q=observer.advance(fields,disk)
                np.testing.assert_allclose(q[:2],pair(t-1),rtol=0,atol=2.e-7)
                disk=aperture(t)
                new=weights(axis,disk,L)
                sums+=np.vstack((q[4:6],q[6:8],q[8:10],moving_aperture(fields,dx,lever,new)))
                lever=new;stored=pair(t)-start
                residual=stored-sums.sum(axis=0)
                assert max(abs(residual))<2.e-7
                row=dict(t=t,D_bar=stored[0],D_fluid=stored[1])
                for key,(b,w) in zip(("interaction","self","drift","aperture"),sums):
                    row[key+"_bar"]=b;row[key+"_fluid"]=w
                row.update(closure_bar=residual[0],closure_fluid=residual[1])
                if t==1:
                    writer=csv.DictWriter(fd,fieldnames=row,lineterminator="\n");writer.writeheader()
                writer.writerow(row)
    finally:observer.close()
    partial.rename(destination)
    print(case,end,sums[0],stored,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=("plus","minus"));parser.add_argument("output",type=Path)
    args=parser.parse_args();record(args.case,args.output)
