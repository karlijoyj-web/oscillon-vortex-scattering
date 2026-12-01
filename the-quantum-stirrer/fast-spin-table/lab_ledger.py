"""Full periodic-cell ledger about the fixed lab origin, including the periodic cut."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from experiment import HERE, ROWS, ZEROS, release
from table_score import score
from ledger import Observer


def stored(fields,axis,dx):
    f,p,re,im=fields
    def angular(v):
        return .5*dx*(axis[None,:]*(np.roll(v,-1,0)-np.roll(v,1,0))-
                      axis[:,None]*(np.roll(v,-1,1)-np.roll(v,1,1)))
    return np.array([-np.sum(p*angular(f)),np.sum(re*angular(im)-im*angular(re))])


def run(job):
    case,output_root=job
    root=output_root/"base"
    event=score(root/(case+".csv"))["out"]
    end=(event["30"] or event["25"] or event["15"])["ledger_t"]
    f,p,z,axis,meta=release(case,"base")
    fields=(f,p,z.real.copy(),z.imag.copy())
    dx=meta["dx"]
    origin=dict(x=0.,y=0.,ox=0.,oy=0.)
    obs=Observer(len(f),dx,.05,.05,whole=True)
    sums=np.zeros((3,2))
    first=stored(fields,axis,dx)
    folder=root/"lab-ledger";folder.mkdir(exist_ok=True)
    path=folder/(case+".csv");tmp=path.with_suffix(".partial")
    if path.exists():raise FileExistsError(path)
    try:
        with tmp.open("x",newline="") as stream:
            for t in range(1,end+1):
                measured=obs.advance(fields,origin)
                sums+=measured[4:].reshape(3,2)
                delta=stored(fields,axis,dx)-first
                err=delta-sums.sum(axis=0)
                if max(abs(err))>1e-6:raise ArithmeticError(f"full-cell closure {case} {t}: {err}")
                row=dict(t=t,D_bar_lab=delta[0],D_fluid_lab=delta[1],interaction_bar=sums[0,0],
                         interaction_fluid=sums[0,1],self_bar=sums[1,0],self_fluid=sums[1,1],
                         drift_bar=sums[2,0],drift_fluid=sums[2,1],close_bar=err[0],close_fluid=err[1])
                if t==1:
                    writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n");writer.writeheader()
                writer.writerow(row)
    finally:
        obs.close()
    tmp.rename(path)
    print(case,"whole-box ledger",end,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases",nargs="*",default=list(ROWS+ZEROS))
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--root",type=Path,default=HERE/"runs")
    args=parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as workers:list(workers.map(run,[(c,args.root) for c in args.cases]))
