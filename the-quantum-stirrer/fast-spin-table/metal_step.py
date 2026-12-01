"""Compensated Metal integration for the additional 1,024-square box check."""
from pathlib import Path
import numpy as np
import torch

from experiment import fft_k2


class MetalStep:
    def __init__(self,n,dx,dt,u,g):
        self.h=dt
        self.kernels=torch.mps.compile_shader(Path(__file__).with_suffix(".metal").read_text())
        self.params=torch.tensor([1/dx**2,u,g,dt,n],device="mps",dtype=torch.float32)
        self.kin=torch.from_numpy(np.expm1(-.5j*dt*fft_k2(n,n*dx)).astype("complex64")).to("mps")
        self.ready=False

    @staticmethod
    def split(a):
        high=a.astype("complex64" if np.iscomplexobj(a) else "float32")
        return [torch.from_numpy(x).to("mps") for x in (high,(a-high).astype(high.dtype))]

    def step(self,f,p,re,im,steps):
        if not self.ready:
            self.f,self.fe=self.split(f)
            self.p,self.pe=self.split(p)
            self.z,self.ze=self.split(re+1j*im)
            self.threads=f.size
            self.ready=True
        def kick(h):
            self.kernels.kick(self.f,self.fe,self.p,self.pe,self.z,self.ze,self.params,h,threads=self.threads)
        kick(.5*self.h)
        for i in range(steps):
            dz=torch.fft.ifft2(torch.fft.fft2(self.z)*self.kin)
            self.kernels.drift(self.f,self.fe,self.p,self.z,self.ze,dz,self.params,threads=self.threads)
            kick(self.h*.5 if i+1==steps else self.h)
        # Keep compensated state resident. Diagnostics receive the sum in double.
        def download(high,low):
            h=high.cpu().numpy()
            return np.add(h,low.cpu().numpy(),dtype=np.complex128 if np.iscomplexobj(h) else np.float64)
        f[:]=download(self.f,self.fe);p[:]=download(self.p,self.pe)
        z=download(self.z,self.ze)
        re[:]=z.real;im[:]=z.imag

    def close(self):
        torch.mps.synchronize()
