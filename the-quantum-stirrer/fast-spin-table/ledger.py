"""Measure the discrete kick-by-kick angular impulse and disk balance independently."""
import argparse
import csv
import ctypes as ct
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from experiment import HERE, ROWS, ZEROS, release, displacement
from table_score import track, score


class Observer:
    def __init__(self,n,dx,dt,g,fast_rows=False,whole=False):
        name="ledger-box.dylib" if whole else ("ledger-rows.dylib" if fast_rows else "ledger.dylib")
        self.lib=ct.CDLL(str(HERE/"runs"/name))
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        self.lib.create.argtypes=[ct.c_int]+[ct.c_double]*4
        self.lib.create.restype=ct.c_void_p
        self.lib.destroy.argtypes=[ct.c_void_p]
        self.lib.ledger_advance.argtypes=[ct.c_void_p]+[arr]*4+[ct.c_int]+[ct.c_double]*4+[arr]
        self.lib.ledger_advance.restype=ct.c_int
        self.handle=self.lib.create(n,dx,dt,.05,g)
        self.steps=round(1/dt)
        if not self.handle: raise RuntimeError("failed to initialize FFT")

    def advance(self,fields,r):
        out=np.zeros(10,dtype="f8")
        ok=self.lib.ledger_advance(self.handle,*fields,self.steps,r["x"],r["y"],r["ox"],r["oy"],out)
        if not ok: raise RuntimeError("failed to allocate angular diagnostics")
        return out

    def close(self):
        self.lib.destroy(self.handle)


def weights(ax,r,length):
    x=displacement(ax-r["x"],length)[None,:]
    y=displacement(ax-r["y"],length)[:,None]
    mask=x*x+y*y<28.8**2
    return (x+(r["x"]-r["ox"]))*mask,(y+(r["y"]-r["oy"]))*mask


def moving_aperture(fields,dx,old,new):
    """Direct integral of the changed lever weights against final momentum densities."""
    f,p,re,im=fields
    dxw,dyw=new[0]-old[0],new[1]-old[1]
    union=np.nonzero((dxw!=0)|(dyw!=0))
    j,i=union
    n=len(f)
    h=.5*dx
    def changed_moment(v):
        return h*(dxw[union]*(v[(j+1)%n,i]-v[(j-1)%n,i])-
                  dyw[union]*(v[j,(i+1)%n]-v[j,(i-1)%n]))
    b=-np.sum(p[union]*changed_moment(f))
    w=np.sum(re[union]*changed_moment(im)-im[union]*changed_moment(re))
    return np.array([b,w])


def audit(job):
    case,mesh,root,limit,fast_rows,trace_dir,first_exit=job
    path=(trace_dir if trace_dir else root/mesh)/(case+".csv")
    rows=track(path)
    result=score(path)
    event=result["out"]["30"] or result["out"]["25"]
    if not event and first_exit:event=result["out"]["15"]
    end=event["ledger_t"] if event else result["valid_to"]
    if limit is not None: end=min(end,limit)
    f,p,z,ax,m=release(case,mesh)
    fields=(f,p,z.real.copy(),z.imag.copy())
    g=0. if case.endswith("-off") else .05
    obs=Observer(len(f),m["dx"],.0125 if mesh=="fine" else .05,g,fast_rows)
    folder=root/mesh/"ledger"
    folder.mkdir(parents=True,exist_ok=True)
    dest=folder/(case+(f"-T{end}" if limit is not None else "")+".csv")
    if dest.exists():raise FileExistsError(dest)
    tmp=dest.with_suffix(".partial")
    initial=np.array([rows["J28"][0],rows["fluidJ28"][0]])
    accum=np.zeros((4,2))
    names=("interaction","self","drift","aperture")
    previous=weights(ax,rows[0],m["L"])
    try:
        with tmp.open("x",newline="") as stream:
            for j in range(end):
                q=obs.advance(fields,rows[j])
                active=np.array([rows["J28"][j],rows["fluidJ28"][j]])
                if max(abs(q[:2]-active))>2e-6:
                    raise ArithmeticError(f"independent fields or disk disagree {case} T{j}: {q[:2]-active}")
                next_w=weights(ax,rows[j+1],m["L"])
                motion=moving_aperture(fields,m["dx"],previous,next_w)
                previous=next_w
                accum+=np.vstack([q[4:6],q[6:8],q[8:10],motion])
                target=np.array([rows["J28"][j+1],rows["fluidJ28"][j+1]])
                delta=target-initial
                residual=delta-accum.sum(axis=0)
                frozen=q[2:4]-q[:2]-q[4:6]-q[6:8]-q[8:10]
                if max(abs(residual))>3e-6 or max(abs(frozen))>1e-7:
                    raise ArithmeticError(f"ledger failed {case} T{j+1}: {residual}, {frozen}")
                row=dict(t=j+1,D_bar=delta[0],D_fluid=delta[1])
                for name,pair in zip(names,accum):
                    row[name+"_bar"]=pair[0];row[name+"_fluid"]=pair[1]
                row.update(close_bar=residual[0],close_fluid=residual[1],
                           fixed_bar=frozen[0],fixed_fluid=frozen[1])
                if j==0:
                    writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n");writer.writeheader()
                writer.writerow(row)
    finally:
        obs.close()
    tmp.rename(dest)
    print(mesh,case,"ledger through",end,"exchange",accum[0],flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mesh",choices=["base","fine","wide"])
    ap.add_argument("cases",nargs="+")
    ap.add_argument("--root",type=Path,default=HERE/"runs")
    ap.add_argument("--limit",type=int)
    ap.add_argument("--jobs",type=int,default=3)
    ap.add_argument("--row-fft",action="store_true")
    ap.add_argument("--trace-dir",type=Path)
    ap.add_argument("--first-exit",action="store_true",help="Use the 15-unit exit if the first leg missed 25.")
    args=ap.parse_args()
    jobs=[(case,args.mesh,args.root,args.limit,args.row_fft,args.trace_dir,args.first_exit) for case in args.cases]
    if args.jobs==1:
        for job in jobs: audit(job)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:list(pool.map(audit,jobs))
