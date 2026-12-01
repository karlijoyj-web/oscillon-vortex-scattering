"""Conservative real scalar and Gross–Pitaevskii evolution from a prepared bar."""
import argparse
import csv
import ctypes as ct
import json
from pathlib import Path
import time
import numpy as np
from scipy import fft

HERE=Path(__file__).resolve().parent

def lap(f,dx):
    return (np.roll(f,1,0)+np.roll(f,-1,0)+np.roll(f,1,1)+np.roll(f,-1,1)-4*f)/dx**2

def fft_k2(n,length):
    k=2*np.pi*fft.fftfreq(n,length/n)
    return k[:,None]**2+k[None,:]**2

def fluid_ground(f,k2,u,g):
    """Solve the stationary real GP equation at fixed mean density."""
    a=np.ones_like(f)
    v=g*f*f
    precondition=.5*k2+2*u+max(.01,.5*v.max())
    for step in range(200):
        h_a=fft.ifft2(.5*k2*fft.fft2(a)).real+(u*(a*a-1)+v)*a
        mu=np.mean(a*h_a)
        residual=h_a-mu*a
        err=float(np.max(abs(residual)))
        if err<1.e-10:
            if a.min()<=0: raise ValueError("The preparation has a phase zero")
            return a,err,step
        a-=.75*fft.ifft2(fft.fft2(residual)/precondition).real
        a/=np.sqrt(np.mean(a*a))
    raise RuntimeError(f"Fluid preparation residual {err}")

def imprint(a,x,y,length,xi,far=None,y0=.17):
    # A neutral periodic pair, positive core at (8.1, .17).
    near=8.1
    far=-length/3 if far is None else far
    k=2*np.pi/length
    half=(near-far)/2
    X,Y=k*(x-(near+far)/2),k*(y-y0)
    F=np.cos(k*half)+1-np.cos(X)-np.cos(Y)+1j*np.sin(k*half)*np.sin(Y)
    w=np.sqrt(2)*xi*k*np.sin(k*half)
    z=a*F/np.sqrt(abs(F)**2+w*w)
    return z/np.sqrt(np.mean(abs(z)**2))

def windings(z,dx,xi):
    """All periodic cell indices, then independent larger contours for isolated cores."""
    phase=np.angle(z)
    if np.ptp(phase)<np.pi: return [],[]
    twopi=2*np.pi
    def wrap(x): return x-twopi*np.rint(x/twopi)
    ux=wrap(np.roll(phase,-1,1)-phase)
    uy=wrap(np.roll(phase,-1,0)-phase)
    q=np.rint((ux+np.roll(uy,-1,1)-np.roll(ux,-1,0)-uy)/twopi).astype(np.int8)
    n=z.shape[0]
    raw=[]; confirmed=[]
    pad=max(1,round(xi/dx))
    for j,i in np.argwhere(q):
        core=[int(q[j,i]),float(((i+1)%n-n/2)*dx),float(((j+1)%n-n/2)*dx)]
        raw.append(core)
        ys=np.arange(j-pad,j+pad+2)%n
        xs=np.arange(i-pad,i+pad+2)%n
        if np.count_nonzero(q[np.ix_(ys[:-1],xs[:-1])])!=1: continue
        box=z[np.ix_(ys,xs)]
        ring=np.r_[box[0,:-1],box[:-1,-1],box[-1,:0:-1],box[:0:-1,0]]
        links=np.angle(np.roll(ring,-1)*ring.conj())
        if np.min(abs(ring)**2)>.10 and np.max(abs(links))<.8*np.pi and round(links.sum()/twopi)==core[0]:
            confirmed.append(core)
    return raw,confirmed

class Native:
    def __init__(self,n,dx,dt,u,g):
        lib=ct.CDLL(str(HERE/"runs"/"coupled.dylib"))
        array=np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags="C_CONTIGUOUS")
        lib.create.argtypes=[ct.c_int]+[ct.c_double]*4; lib.create.restype=ct.c_void_p
        lib.advance.argtypes=[ct.c_void_p]+[array]*4+[ct.c_int]; lib.advance.restype=None
        lib.destroy.argtypes=[ct.c_void_p]; lib.destroy.restype=None
        self.lib=lib
        self.handle=lib.create(n,dx,dt,u,g)
        if not self.handle: raise RuntimeError("FFT setup failed")

    def step(self,f,p,re,im,steps):
        self.lib.advance(self.handle,f,p,re,im,steps)

    def close(self):
        self.lib.destroy(self.handle)

class Reference:
    """Portable implementation of the same Strang step, directly in NumPy and SciPy."""
    def __init__(self,n,dx,dt,u,g):
        self.dx,self.h,self.u,self.g=dx,dt,u,g
        self.kin=np.exp(-.5j*dt*fft_k2(n,n*dx))

    def step(self,f,p,re,im,steps):
        z=re+1j*im
        def kick(dt):
            rho=abs(z)**2; s=f*f
            p[:]+=dt*(lap(f,self.dx)+f*(-1+s*(1-1.08*s)-2*self.g*rho))
            z[:]*=np.exp(-1j*dt*(self.u*(rho-1)+self.g*s))
        for _ in range(steps):
            kick(self.h/2)
            f+=self.h*p
            z=fft.ifft2(fft.fft2(z)*self.kin)
            kick(self.h/2)
        re[:]=z.real; im[:]=z.imag

    def close(self): pass

class Meter:
    def __init__(self,x,y,dx,k2,u,g):
        self.x,self.y,self.dx,self.k2,self.u,self.g=x,y,dx,k2,u,g
        r2=x*x+y*y
        self.core=r2<=28.8**2
        self.fluid=r2<=24**2
        self.moment=(x+1j*y)**2*self.core
        self.inertia=r2*self.core

    def read(self,t,f,p,re,im):
        x,y,dx=self.x,self.y,self.dx
        z=re+1j*im
        rho=re*re+im*im
        s=f*f
        left,right=np.roll(f,1,1),np.roll(f,-1,1)
        below,above=np.roll(f,1,0),np.roll(f,-1,0)
        scalar=.5*p*p+s*(.5+s*(-.25+.18*s))
        scalar+=((left-f)**2+(right-f)**2+(above-f)**2+(below-f)**2)/(4*dx**2)
        kinetic=.5*np.sum(self.k2*abs(fft.fft2(z,norm="ortho"))**2)*dx**2
        H=kinetic+dx**2*np.sum(scalar+self.u/2*(rho-1)**2+self.g*s*rho)
        Q=dx**2*np.sum(s*self.moment)
        E2=dx**2*np.sum(scalar*self.moment)
        raw,cores=windings(z,dx,1/np.sqrt(2*self.u))
        # Centered differences for local angular momentum; full kinetic energy above is spectral.
        dth_z=(x*(np.roll(z,-1,0)-np.roll(z,1,0))-y*(np.roll(z,-1,1)-np.roll(z,1,1)))/(2*dx)
        j_fluid=np.imag(z.conj()*dth_z)
        j_scalar=-p*(x*(above-below)-y*(right-left))/(2*dx)
        row=dict(t=t,H=H,N=dx**2*rho.sum(),Ephi=dx**2*scalar.sum(),
                 Ephi_core=dx**2*scalar[self.core].sum(),Q_re=Q.real,Q_im=Q.imag,
                 I=dx**2*np.sum(s*self.inertia),E2_re=E2.real,E2_im=E2.imag,
                 E_inertia=dx**2*np.sum(scalar*self.inertia),rho_min=rho[self.fluid].min(),
                 rho_max=rho[self.fluid].max(),J_fluid24=dx**2*j_fluid[self.fluid].sum(),
                 J_bar28=dx**2*j_scalar[self.core].sum(),raw=json.dumps(raw),cores=json.dumps(cores))
        return row,scalar,rho

def run(args):
    with np.load(args.bar,allow_pickle=False) as z:
        f,p,length=z["phi"],z["pi"],float(z["L"])
    n=f.shape[0]; dx=length/n; k2=fft_k2(n,length)
    if f.shape!=(n,n) or p.shape!=f.shape or args.dt>=dx/np.sqrt(2):
        raise ValueError("Invalid grid or scalar CFL")
    v=(np.arange(n)+.5-n/2)*dx
    x,y=np.meshgrid(v,v)
    if args.mode=="reverse":
        f,p=f[::-1].copy(),p[::-1].copy()
    if args.mode=="standing":
        f,p=(f+f[::-1])/2,(p+p[::-1])/2
    g=0 if args.mode=="free" else args.g
    prep_g=g if args.prep_g is None else args.prep_g
    a,err,iterations=fluid_ground(f,k2,args.u,prep_g)
    if args.asym:
        a*=1+.001*np.exp(-((x-6.4)**2+(y-2.5)**2)/8)
        a/=np.sqrt(np.mean(a*a))
    z=imprint(a,x,y,length,1/np.sqrt(2*args.u)) if args.seed else a.astype(complex)
    re,im=z.real.copy(),z.imag.copy()
    cls=Reference if args.reference else Native
    engine=cls(n,dx,args.dt,args.u,g)
    meter=Meter(x,y,dx,k2,args.u,g)
    steps=round(args.time/args.dt); stride=round(args.sample/args.dt)
    if stride<1 or steps%stride or not np.isclose(stride*args.dt,args.sample):
        raise ValueError("Sample interval and duration must land on complete steps")
    dest=args.out
    dest.mkdir(parents=True,exist_ok=False)
    meta=dict(bar=args.bar.name,length=length,n=n,dx=dx,dt=args.dt,u=args.u,g=g,mode=args.mode,
              seed=args.seed,asym=args.asym,time=args.time,sample=args.sample,
              prepare_g=prep_g,prepare_residual=err,prepare_iterations=iterations,backend=cls.__name__)
    (dest/"setup.json").write_text(json.dumps(meta,indent=2)+"\n")
    frames=[]; start=time.perf_counter()
    crop=np.flatnonzero(abs(v)<24)
    crop=crop[::max(1,round(.5/dx))]
    sub=np.ix_(crop,crop)
    try:
        with (dest/"history.partial").open("x",newline="") as stream:
            for index in range(0,steps+1,stride):
                t=index*args.dt
                row,e,rho=meter.read(t,f,p,re,im)
                if index==0:
                    writer=csv.DictWriter(stream,fieldnames=row.keys())
                    writer.writeheader()
                writer.writerow(row)
                if args.frames and np.isclose(t/5,round(t/5)):
                    frames.append((t,e[sub].astype("f4"),rho[sub].astype("f4"),
                                   np.angle(re[sub]+1j*im[sub]).astype("f4")))
                if np.isclose(t/100,round(t/100)):
                    stream.flush()
                    print(dest.name,"t",round(t,2),"elapsed",round(time.perf_counter()-start,1),flush=True)
                if index<steps: engine.step(f,p,re,im,stride)
    finally: engine.close()
    if not all(np.isfinite(a).all() for a in (f,p,re,im)):
        raise FloatingPointError("Nonfinite terminal state")
    if frames:
        ts,energies,densities,phases=zip(*frames)
        np.savez_compressed(dest/"frames.npz",x=v[crop],t=ts,scalar=energies,rho=densities,phase=phases)
    np.savez_compressed(dest/"end.npz",phi=f,pi=p,psi_re=re,psi_im=im,L=length)
    (dest/"history.partial").rename(dest/"history.csv")
    print(dest.name,"complete in",round(time.perf_counter()-start,1),"seconds",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bar",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--mode",choices=["turn","reverse","standing","free"],default="turn")
    ap.add_argument("--u",type=float,default=.05)
    ap.add_argument("--g",type=float,default=.05)
    ap.add_argument("--prep-g",type=float,help="Optional initial density coupling before release")
    ap.add_argument("--dt",type=float,default=.1)
    ap.add_argument("--time",type=float,default=420)
    ap.add_argument("--sample",type=float,default=1)
    ap.add_argument("--reference",action="store_true")
    ap.add_argument("--seed",action="store_true")
    ap.add_argument("--asym",action="store_true")
    ap.add_argument("--frames",action="store_true")
    run(ap.parse_args())
