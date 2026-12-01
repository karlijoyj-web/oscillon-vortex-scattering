"""Prepare the 256-unit box at spacing 0.25 from the same compactly tapered rest state."""
import hashlib
import json
from pathlib import Path
import numpy as np
from experiment import HERE,STIR,fluid_ground,fft_k2,imprint,XI
from flyby import boosted


def main():
    source=STIR/"inputs/fine.npz"
    with np.load(source,allow_pickle=False) as s:
        f0,p0=s["phi"],s["pi"]
        assert f0.shape==(512,512) and float(s["L"])==128.
    dx=.25;L=256.;v=.20
    axis=(np.arange(512)+.5-256)*dx
    edge=np.hypot(axis[None,:],axis[:,None])>=52
    assert max(np.max(abs(a[edge])) for a in (f0,p0))<1e-12
    f,p=boosted(np.pad(f0,256),np.pad(p0,256),dx,v)
    f,p=(np.roll(a,(-144,32),(0,1)) for a in (f,p))
    ax=(np.arange(1024)+.5-512)*dx
    x,y=np.meshgrid(ax,ax)
    amp,residual,_=fluid_ground(f,fft_k2(1024,L),.05,.05)
    z=imprint(amp,x+8.1,y,L,XI,far=-48+8.1,y0=.17)
    with np.load(STIR/"six-flyby-spins/refinement/launches/v20-right.npz",allow_pickle=False) as original:
        # Compare after undoing the translation on each periodic grid.
        errors=[];central=[];locations=[];relative=[]
        for a,k in ((f,"phi"),(p,"pi")):
            large=np.roll(a,(144,-32),(0,1))[256:768,256:768]
            small=np.roll(original[k],(144,-32),(0,1))
            delta=abs(large-small)
            errors.append(float(delta.max()))
            central.append(float(delta[np.hypot(axis[None,:],axis[:,None])<52].max()))
            locations.append([float(axis[i]) for i in np.unravel_index(np.argmax(delta),delta.shape)])
            relative.append(float(np.linalg.norm(delta)/np.linalg.norm(small)))
    if max(central)>1e-9 or max(errors)>1e-5:raise ValueError(f"boost disagreement {errors} in core {central}")
    dest=HERE/"return-run/launches/v20-right-widefine.npz"
    meta=dict(L=L,dx=dx,offset=8.,y0=-36.,speed=v,ground_residual=residual,
              common_scalar_errors=errors,central_errors=central,worst_yx=locations,relative_L2=relative,
              rest_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    with dest.open("xb") as out:np.savez_compressed(out,phi=f,pi=p,psi=z,meta=json.dumps(meta))
    print("wide fine release",errors,"ground residual",residual,flush=True)


if __name__=="__main__":main()
