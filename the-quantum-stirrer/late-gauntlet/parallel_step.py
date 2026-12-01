"""Load the double-precision, CPU row-batched variant of the independent solver."""
import ctypes as ct
from pathlib import Path
import numpy as np


class ParallelStep:
    def __init__(self,n,dx,dt,u,g,parts):
        lib = ct.CDLL(str(Path(__file__).with_name("parallel.dylib")))
        array = np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags="C_CONTIGUOUS")
        lib.parallel_create.argtypes = [ct.c_int]+[ct.c_double]*4+[ct.c_int]
        lib.parallel_create.restype = ct.c_void_p
        lib.parallel_steps.argtypes = [ct.c_void_p]+[array]*4+[ct.c_int]
        lib.parallel_steps.restype = None
        lib.parallel_close.argtypes = [ct.c_void_p]
        lib.parallel_close.restype = None
        self.lib = lib
        self.handle = lib.parallel_create(n,dx,dt,u,g,parts)
        if not self.handle:
            raise RuntimeError("Could not initialize parallel FFTs")

    def step(self,f,p,re,im,steps):
        self.lib.parallel_steps(self.handle,f,p,re,im,steps)

    def close(self):
        self.lib.parallel_close(self.handle)
