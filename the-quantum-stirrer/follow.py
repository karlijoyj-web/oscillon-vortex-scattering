"""Recenter on the energy of the actual scalar; compare preparations of identical density."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy import fft
from stir import HERE, Native, Reference, fluid_ground, fft_k2, imprint, windings

def displacement(value,period):
    return (value+period/2)%period-period/2

def moving_meter(f,p,axis,center,L,dx):
    rx=displacement(axis-center.real,L);ry=displacement(axis-center.imag,L)
    ix=np.flatnonzero(abs(rx)<32); iy=np.flatnonzero(abs(ry)<32); n=len(f)
    idx=np.ix_(iy,ix); b=f[idx];s=b*b
    pot=s*(.5+s*(-.25+.18*s))
    energy=.5*p[idx]**2+pot
    for jy,jx in ((iy,(ix+1)%n),(iy,(ix-1)%n),((iy+1)%n,ix),((iy-1)%n,ix)):
        energy+=(f[np.ix_(jy,jx)]-b)**2/(4*dx**2)
    z=rx[ix][None,:]+1j*ry[iy][:,None]
    mask=abs(z)<28.8
    shift=(energy[mask]*z[mask]).sum()/energy[mask].sum()
    mask=abs(z-shift)<28.8
    e=energy[mask]; q=s[mask]; coord=z[mask]+center
    new=(coord*e).sum()/e.sum()
    a=(q*coord).sum();b2=(q*coord**2).sum()
    return new,dict(E=e.sum()*dx**2,Ex=new.real,Ey=new.imag,weight=q.sum(),
                    x1=a.real,y1=a.imag,qre=b2.real,qim=b2.imag,radial=(q*abs(coord)**2).sum())

def near(candidates,previous,sign,L):
    opts=[complex(x,y) for q,x,y in candidates if q==sign]
    if not opts: return None
    def delta(z):return complex(displacement(z.real-previous.real,L),displacement(z.imag-previous.imag,L))
    return previous+min((delta(z) for z in opts),key=abs)

def energy_audit(f,p,z,dx,k2,high,g):
    s=f*f;rho=abs(z)**2
    kinetic=.5*k2*abs(fft.fft2(z,norm="ortho"))**2
    bonds=((np.roll(f,1,0)-f)**2+(np.roll(f,1,1)-f)**2)/(2*dx**2)
    density=.5*p*p+s*(.5+s*(-.25+.18*s))+bonds+.025*(rho-1)**2+g*s*rho
    total=dx**2*(kinetic.sum()+density.sum())
    return total,dx**2*kinetic[high].sum()/total,dx**2*rho.sum()

def run(bar,out,mode,end,h,reference,spin="native",right=False,y0=.17):
    with np.load(bar) as data:
        f,p,L=data["phi"], data["pi"],float(data["L"])
    n=len(f);dx=L/n
    a=(np.arange(n)+.5-n/2)*dx
    x,y=np.meshgrid(a,a)
    if spin=="standing":
        f=(f+f[::-1])/2
        p=(p+p[::-1])/2
    dtheta=(x*(np.roll(f,-1,0)-np.roll(f,1,0))-y*(np.roll(f,-1,1)-np.roll(f,1,1)))/(2*dx)
    component=(p*dtheta).sum()/(dtheta*dtheta).sum()*dtheta
    if spin=="opposite":p=p-2*component
    if spin=="zero":p=p-component
    starting_spin=-dx**2*(p*dtheta).sum()
    starting_kinetic=.5*dx**2*(p*p).sum()
    k2=fft_k2(n,L)
    aks=abs(2*np.pi*fft.fftfreq(n,dx))
    high=np.maximum(aks[:,None],aks[None,:])>.7*np.pi/dx
    amp,_,_=fluid_ground(f,k2,.05,.05)
    # Same starting density in all four interventions, far partner fixed in physical units.
    far_x=2*8.1+128/3 if right else -128/3
    z=imprint(amp,x,y,L,np.sqrt(10),far=far_x,y0=y0)
    if mode=="erase":z=abs(z).astype(complex)
    if mode=="conjugate":z=z.conj()
    if mode=="dry":z=np.ones_like(z)
    re,im=z.real.copy(),z.imag.copy()
    g=0 if mode in ("off","dry") else .05
    engine=(Reference if reference else Native)(n,dx,h,.05,g)
    previous=complex(8.1,y0);other=complex(far_x,y0);center=0j
    sign=-1 if mode=="conjugate" else 1
    rate=round(1/h)
    if not np.isclose(h*rate,1):raise ValueError("Need whole unit samples")
    with out.open("x",newline="") as stream:
        for t in range(end+1):
            center,record=moving_meter(f,p,a,center,L,dx)
            raw,cores=windings(re+1j*im,dx,np.sqrt(10))
            pos=near(raw,previous,sign,L); verified=near(cores,previous,sign,L)
            if pos is not None: previous=pos
            partner=near(raw,other,-sign,L)
            if partner is not None:other=partner
            blank=complex(np.nan,np.nan)
            measured=pos if pos is not None else blank
            far=partner if partner is not None else blank
            record.update(t=t,vx=measured.real,vy=measured.imag,far_x=far.real,far_y=far.imag,
                          starting_spin=starting_spin,starting_kinetic=starting_kinetic,
                          near_verified=int(verified is not None and abs(verified-measured)<dx),
                          raw=len(raw),confirmed=len(cores),rho_min=float(np.min(re*re+im*im)))
            if t%5==0:
                total,high_fraction,particles=energy_audit(f,p,re+1j*im,dx,k2,high,g)
                if t==0: initial=total
                record.update(H=total,relative_H=total/initial-1,high_k_fraction=high_fraction,N=particles)
            else:
                record.update(H=np.nan,relative_H=np.nan,high_k_fraction=np.nan,N=np.nan)
            if t==0:writer=csv.DictWriter(stream,fieldnames=record.keys());writer.writeheader()
            writer.writerow(record)
            if t%200==0:stream.flush();print(out.stem,t,flush=True)
            if t<end:engine.step(f,p,re,im,rate)
    engine.close()

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bar",required=True,type=Path);ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--mode",choices=["turn","off","erase","conjugate","dry"],default="turn")
    ap.add_argument("--spin",choices=["native","opposite","zero","standing"],default="native")
    ap.add_argument("--right",action="store_true")
    ap.add_argument("--pair-y",type=float,default=.17)
    ap.add_argument("--end",type=int,default=850);ap.add_argument("--dt",type=float,default=.1)
    ap.add_argument("--reference",action="store_true")
    a=ap.parse_args();run(a.bar,a.out,a.mode,a.end,a.dt,a.reference,a.spin,a.right,a.pair_y)
