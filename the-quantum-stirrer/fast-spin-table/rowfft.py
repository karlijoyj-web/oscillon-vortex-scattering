"""Independent ordering of the two Fourier axes for a long, double-precision check."""
import ctypes as ct
import numpy as np
from experiment import HERE

class RowFFT:
    def __init__(self,n,dx,dt,u,g):
        self.lib=ct.CDLL(str(HERE/"runs/rowfft.dylib"))
        self.lib.create.argtypes=[ct.c_int]+[ct.c_double]*4
        self.lib.create.restype=ct.c_void_p
        arr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags="C_CONTIGUOUS")
        self.lib.row_advance.argtypes=[ct.c_void_p]+[arr]*4+[ct.c_int]
        self.lib.row_advance.restype=None
        self.lib.destroy.argtypes=[ct.c_void_p]
        self.lib.destroy.restype=None
        self.handle=self.lib.create(n,dx,dt,u,g)
        if not self.handle:raise RuntimeError("FFT setup failed")

    def step(self,f,p,re,im,steps):
        self.lib.row_advance(self.handle,f,p,re,im,steps)

    def close(self):
        self.lib.destroy(self.handle)
