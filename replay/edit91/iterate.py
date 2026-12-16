"""Independent optional GPU integer iteration. Verify every output on the CPU."""
import numpy as np
import ctypes as C
import time,sys
from pathlib import Path
from device import GPU,device,P,addr,require
from weights import digest
def compute(graph,cfg,binary):
    if binary.exists():raise FileExistsError(binary)
    tic=time.monotonic()
    b,w,k=map(int,(cfg/'settings.txt').read_text('ascii').split())
    require(5<=b<=50 and 1<=w<=2**60 and 0<k<=5000,'settings')
    gpu=GPU('iterate.cu',b'step')
    print('device',gpu.meta,flush=True)
    d=gpu.d;buff=[]
    def stage(a):
        z=device(d.cuMemAlloc,a.nbytes)
        buff.append(z);device(d.cuMemcpyHtoD,z,a.ctypes.data,a.nbytes)
        return P(int(z))
    try:
        rows=np.memmap(graph/'rows.bin',dtype='<u4',mode='r')
        n=rows.size-1
        need1=np.memmap(graph/'to.bin',dtype='<u4',mode='r')
        syms=np.memmap(graph/'symbols.bin',dtype='<u2',mode='r')
        wt=np.fromfile(cfg/'weights.bin',dtype='<u8')
        require(0<n<2**31 and rows[0]==0 and rows[-1]==len(need1)==len(syms)<2**32,'csr')
        for a in range(0,n,2000000):
            require(np.max(np.diff(rows[a:a+2000001]))<=8,'degrees')
        require(need1.max()<n and syms.max()<wt.size and 0<wt.min() and wt.max()<2**b,'range')
        fixed=[C.c_int(n),C.c_int(b),stage(rows),stage(need1),stage(syms),stage(wt)]
        v=np.full(n,w,dtype='<u8')
        x,y=stage(v),stage(v)
        err=np.zeros(1,dtype='<u4');ep=stage(err)
        for i in range(1,k+1):
            args=(*fixed,x,y,ep)
            block=(P*len(args))(*(addr(a) for a in args))
            device(d.cuLaunchKernel,gpu.function,(n+127)//128,1,1,128,1,1,0,gpu.stream,addr(block),0)
            x,y=y,x
            if i%80==0 or i==k:
                device(d.cuStreamSynchronize,gpu.stream)
                device(d.cuMemcpyDtoH,err.ctypes.data,ep.value,4)
                require(not err[0],'range overflow')
                device(d.cuMemcpyDtoH,v.ctypes.data,x.value,8)
                print(i,int(v[0]),round(time.monotonic()-tic,2),flush=True)
        device(d.cuMemcpyDtoH,v.ctypes.data,x.value,v.nbytes)
        with binary.open('xb') as f:v.tofile(f)
        print('potential',n,digest(binary),flush=True)
    finally:
        for p in buff:device(d.cuMemFree,p)
        gpu.close()
if __name__=='__main__':
    compute(*(Path(a) for a in sys.argv[1:]))
