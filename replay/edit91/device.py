"""NVRTC calls adapted from the local 36-site prefix study, circle/device.py."""
import ctypes as C
import hashlib
from importlib.metadata import version
from pathlib import Path
BASE=Path(__file__).resolve().parent
def require(v,m):
    if not v:raise ValueError(m)
P = C.c_void_p
addr = C.addressof


def sha(data):
    return hashlib.sha256(data).hexdigest()


def device(call,*args):
    status,*out=call(*args)
    if int(status): raise RuntimeError((call.__name__,str(status)))
    return out[0] if len(out)==1 else out

class GPU:
    def __init__(self, kernel='ring.cu', entry=b'scan',more=None):
        from cuda.bindings import driver as d, nvrtc as rt
        self.d=d
        device(d.cuInit,0)
        self.dev=device(d.cuDeviceGet,0)
        ctx=device(d.cuDevicePrimaryCtxRetain,self.dev)
        device(d.cuCtxSetCurrent,ctx)
        cap=device(d.cuDeviceComputeCapability,self.dev)
        name=device(d.cuDeviceGetName,128,self.dev).split(b"\0")[0].decode().strip()
        require(cap[0]>=8,"compile target requires sm80 or later")
        flags=["--std=c++17","--gpu-architecture=sm_%d%d"%tuple(cap)]
        src=(BASE/kernel).read_bytes()
        if more:src+=b'\n'+(BASE/more).read_bytes()
        prog=device(rt.nvrtcCreateProgram,src,kernel.encode(),0,[],[])
        try:
            status=rt.nvrtcCompileProgram(prog,len(flags),[f.encode() for f in flags])[0]
            if int(status):
                msg=b" "*device(rt.nvrtcGetProgramLogSize,prog)
                device(rt.nvrtcGetProgramLog,prog,msg)
                raise RuntimeError(msg.rstrip(b"\x00").decode())
            cubin=b" "*device(rt.nvrtcGetCUBINSize,prog)
            device(rt.nvrtcGetCUBIN,prog,cubin)
        finally:
            device(rt.nvrtcDestroyProgram,prog)
        self.meta=dict(device=name,capability=cap,driver_api=device(d.cuDriverGetVersion),
                       nvrtc=device(rt.nvrtcVersion),bindings=version("cuda-bindings"),
                       flags=flags,native_sha256=sha(cubin),threads_per_block=128)
        self.mod=device(d.cuModuleLoadData,cubin)
        self.function=device(d.cuModuleGetFunction,self.mod,entry)
        self.stream=device(d.cuStreamCreate,0)
        self.launches=0


    def close(self):
        d = self.d
        device(d.cuStreamDestroy, self.stream)
        device(d.cuModuleUnload, self.mod)
        device(d.cuCtxSetCurrent, 0)
        device(d.cuDevicePrimaryCtxRelease, self.dev)
