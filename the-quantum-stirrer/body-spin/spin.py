"""Measure scalar shape and mechanical spin in a disk carried with the bar."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
PARENT=HERE.parent
sys.path.insert(0,str(PARENT))
from follow import moving_meter, displacement
from stir import Native, Reference, fft_k2, fluid_ground, imprint, windings

RADII=(16.,28.8,36.)


def centered_moments(w,z):
    total=w.sum()
    center=(w*z).sum()/total
    d=z-center
    q=(w*d*d).sum()
    inertia=(w*(d.real*d.real+d.imag*d.imag)).sum()
    if abs(q)>inertia*(1.+2e-12) or inertia<=0:
        raise ValueError("Impossible second moment")
    return center,q,inertia


def read(f,p,re,im,axis,center,L,dx,g):
    rx=displacement(axis-center.real,L)
    ry=displacement(axis-center.imag,L)
    ix=np.flatnonzero(abs(rx)<=36);iy=np.flatnonzero(abs(ry)<=36)
    n=len(f)
    idx=np.ix_(iy,ix)
    b,pi=f[idx],p[idx]
    R,I=re[idx],im[idx]
    q=b*b
    coords=rx[ix][None,:]+1j*ry[iy][:,None]
    mag2=coords.real**2+coords.imag**2
    left,right=np.ix_(iy,(ix-1)%n),np.ix_(iy,(ix+1)%n)
    down,up=np.ix_((iy-1)%n,ix),np.ix_((iy+1)%n,ix)
    fx=(f[right]-f[left])/(2*dx)
    fy=(f[up]-f[down])/(2*dx)
    energy=.5*pi*pi+q*(.5+q*(-.25+.18*q))
    for neighbor in (left,right,down,up):
        energy+=(f[neighbor]-b)**2/(4*dx*dx)
    momentum=-pi*(fx+1j*fy)
    fluid_current=(R*(im[right]-im[left])-I*(re[right]-re[left])+
                   1j*(R*(im[up]-im[down])-I*(re[up]-re[down])))/(2*dx)
    force=2*g*(R*R+I*I)*b*(fx+1j*fy)
    values={}
    for radius in RADII:
        mask=mag2<radius**2
        code={16.:"16",28.8:"28",36.:"36"}[radius]
        e,z=energy[mask],coords[mask]
        ce,qe,ie=centered_moments(e,z)
        _,qs,iss=centered_moments(q[mask],z)
        lever=(z-ce).conjugate()
        P=momentum[mask].sum()*dx**2
        values.update({f"E{code}":e.sum()*dx**2,f"J{code}":(lever*momentum[mask]).imag.sum()*dx**2,
                       f"T{code}":(lever*force[mask]).imag.sum()*dx**2,
                       f"fluidJ{code}":(lever*fluid_current[mask]).imag.sum()*dx**2,
                       f"Px{code}":P.real,f"Py{code}":P.imag,
                       f"Eqx{code}":qe.real,f"Eqy{code}":qe.imag,f"EI{code}":ie,
                       f"Sqx{code}":qs.real,f"Sqy{code}":qs.imag,f"SI{code}":iss})
        if code=="28":
            use=e>=.45*e.max()
            cb,qb,ib=centered_moments(e[use],z[use])
            values.update(Bqx28=qb.real,Bqy28=qb.imag,BI28=ib,
                          bright_x=center.real+cb.real,bright_y=center.imag+cb.imag)
    return values


def initial(kind,mode,mesh):
    if kind=="flyby":
        name={"base":"tracks/v11-right.npz","wide":"checks/wide-v11-right.npz",
              "fine":"checks/fine-v11-right.npz"}[mesh]
        with np.load(PARENT/"flyby"/name,allow_pickle=False) as s:
            f,p,z=s["phi"],s["pi"],s["psi"]
            import json
            meta=json.loads(s["meta"].item())
        return f,p,z,meta["L"],complex(8,-36)
    with np.load(PARENT/"inputs"/(mesh+".npz"),allow_pickle=False) as s:
        f,p,L=s["phi"],s["pi"],float(s["L"])
    n=len(f);dx=L/n
    ax=(np.arange(n)+.5-n/2)*dx
    x,y=np.meshgrid(ax,ax)
    amp,_,_=fluid_ground(f,fft_k2(n,L),.05,.05)
    z=imprint(amp,x,y,L,np.sqrt(10),far=-128/3,y0=.17)
    return f,p,z,L,0j


def run(kind,mode,mesh,h,end,sample,out,reference):
    f,p,z,L,center=initial(kind,mode,mesh)
    if mode=="blue":
        z=z.conj()
    if mode=="erased":
        z=abs(z).astype(complex)
    g=0 if mode=="off" else .05
    re,im=z.real.copy(),z.imag.copy()
    n=len(f);dx=L/n
    ax=(np.arange(n)+.5-n/2)*dx
    stride=round(sample/h)
    if not np.isclose(stride*h,sample) or not np.isclose(end/sample,round(end/sample)):
        raise ValueError("Cadence must land on a full integrator step")
    engine=(Reference if reference else Native)(n,dx,h,.05,g)
    out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists():
        raise FileExistsError(out)
    partial=out.with_suffix(".partial")
    try:
        with partial.open("x",newline="") as fd:
            for it in range(round(end/sample)+1):
                t=it*sample
                center,_=moving_meter(f,p,ax,center,L,dx)
                row=dict(t=t,x=center.real,y=center.imag)
                row.update(read(f,p,re,im,ax,center,L,dx,g))
                if not it:
                    writer=csv.DictWriter(fd,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                if it%50==0:fd.flush()
                if it%350==0:print(out.stem,round(t,2),flush=True)
                if it<round(end/sample):
                    engine.step(f,p,re,im,stride)
    finally:
        engine.close()
    partial.rename(out)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind",choices=["tip","flyby"])
    ap.add_argument("mode",choices=["orange","blue","off","erased"])
    ap.add_argument("out",type=Path)
    ap.add_argument("--mesh",choices=["base","wide","fine"],default="base")
    ap.add_argument("--dt",type=float,default=.05)
    ap.add_argument("--end",type=int,required=True)
    ap.add_argument("--sample",type=float,default=1.)
    ap.add_argument("--reference",action="store_true")
    a=ap.parse_args()
    run(a.kind,a.mode,a.mesh,a.dt,a.end,a.sample,a.out,a.reference)
