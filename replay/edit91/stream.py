"""Stream the exact graph stored on the host. The CPU reference program
checks all inequalities on uncompressed rows after GPU iteration."""
import time,sys,json,math,os
import ctypes as C
import numpy as np
from pathlib import Path
from device import GPU,device,P,addr,require
from weight_full import digest,features
U=C.c_uint; K=C.c_uint64
class Streams:
    def __init__(self,folder,compact):
        m=GPU('wide.cu',b'strict')
        self.m=m;self.d=d=m.d;self.allocs=[]
        self.streams=[m.stream,device(d.cuStreamCreate,0)]
        self.fn={f:device(d.cuModuleGetFunction,m.mod,f.encode()) for f in ('strict','pairpass','observe')}
        self.key=np.fromfile(folder/'keys.bin',dtype='<u4')
        require(len(self.key)>0 and self.key.max()<262144 and len(self.key)==len(np.unique(self.key)),'keys')
        self.to=a=np.memmap(folder/'to.bin',mode='c',dtype='<u4')
        self.n=n=(compact/'packed.bin').stat().st_size//4
        group=np.fromfile(compact/'group.bin',dtype='<u8')
        require(n>0 and len(group)==(n+31)//32+1 and group[-1]==len(a),'shape')
        require(n<2**31 and len(a)<2**34 and a.max()<n,'destination range')
        self.g=self.put(group);self.dat=self.put(np.memmap(compact/'packed.bin',mode='r',dtype='<u4'))
        sz=1<<24
        self.parts=[]
        for i in range(0,n,sz):
            hi=min(i+sz,n)
            aa=int(group[i//32]);bb=int(group[(hi+31)//32])
            require(aa<=bb<=len(a) and (bb-aa)<=8*(hi-i),'tile')
            self.parts.append((i,hi,aa,bb))
        peak=max(t[3]-t[2] for t in self.parts)*4
        self.buffer=[self.alloc(peak) for _ in range(2)]
        self.pool=[self.alloc(4*n) for _ in range(4)] if mode=='fit' else [self.alloc(8*n) for _ in range(2)]
        self.pinned=False
        reserve=3200 if mode=='fit' else 5400
        spare=int(device(d.cuMemGetInfo)[0])-(reserve<<20)-(64<<20)
        self.split=min(len(self.parts)-1,max([j+1 for j,part in enumerate(self.parts) if part[3]*4<spare]+[0]))
        if self.split:self.cache=self.put(a[:self.parts[self.split-1][3]])
        if not os.getenv('NO_PIN'):
            res=d.cuMemHostRegister(a.ctypes.data,a.nbytes,0)
            self.pinned=not int(res[0])
            if not self.pinned:print('pageable',res,flush=True)
        print('started',m.meta,'states',n,'cached tiles',self.split,'of',len(self.parts),
              'pinned',self.pinned,'free',int(device(d.cuMemGetInfo)[0]),flush=True)
    def alloc(self,size):
        ptr=device(self.d.cuMemAlloc,int(size))
        self.allocs.append(ptr);return P(int(ptr))
    def put(self,a):
        ptr=self.alloc(a.nbytes);self.feed(ptr,a);return ptr
    def feed(self,ptr,a):
        device(self.d.cuMemcpyHtoD,ptr.value,a.ctypes.data,a.nbytes)
    def sync(self):
        for stream in self.streams:device(self.d.cuStreamSynchronize,stream)
    def passall(self,key,*args):
        d=self.d
        def launch(t,b,data,stream):
            lo,hi,aa,bb=t
            pp=(U(lo),U(hi),self.dat,self.g,K(b),data,*args)
            buf=(P*len(pp))(*(addr(x) for x in pp))
            device(d.cuLaunchKernel,self.fn[key],(hi-lo+127)//128,1,1,128,1,1,0,stream,addr(buf),0)
        for j in range(self.split,len(self.parts)):
            t=self.parts[j];_,_,a,b=t
            k=(j-self.split)&1
            stream=self.streams[k]
            if self.pinned:
                device(d.cuMemcpyHtoDAsync,self.buffer[k].value,self.to.ctypes.data+4*a,(b-a)*4,stream)
            else:
                device(d.cuStreamSynchronize,stream)
                device(d.cuMemcpyHtoD,self.buffer[k].value,self.to.ctypes.data+4*a,(b-a)*4)
            launch(t,a,self.buffer[k],stream)
            if j==self.split and self.split:
                t0=(0,self.parts[self.split-1][1],0,self.parts[self.split-1][3])
                launch(t0,0,self.cache,self.streams[1])
        self.sync()
    def close(self):
        self.sync()
        if self.pinned:device(self.d.cuMemHostUnregister,self.to.ctypes.data)
        device(self.d.cuStreamDestroy,self.streams[1])
        for ptr in reversed(self.allocs):device(self.d.cuMemFree,ptr)
        self.m.close()
    def strict(self,dest,binary):
        if binary.exists():raise FileExistsError(binary)
        d=self.d
        b,w,k=map(int,(dest/'settings.txt').read_text().split())
        require(5<=b<=50 and 0<w<=2**60 and 0<k<=6000,'specification')
        table=np.zeros(262144,dtype='<u8')
        u=np.fromfile(dest/'weights.bin',dtype='<u8')
        require(u.size==len(self.key) and u.min()>0 and u.max()<1<<b,'weights')
        table[self.key]=u
        weights=self.put(table)
        x,y=self.pool
        tmp=np.full(min(self.n,1<<24),w,dtype='<u8')
        for i in range(0,self.n,len(tmp)):
            self.feed(P(x.value+8*i),tmp[:min(len(tmp),self.n-i)])
        err=np.zeros(1,dtype='<u4');bad=self.put(err)
        start=time.monotonic()
        for i in range(1,k+1):
            self.passall('strict',U(b),weights,x,y,bad)
            x,y=y,x
            if i%16==0 or i==k or i<=3:
                device(d.cuMemcpyDtoH,err.ctypes.data,bad.value,4)
                require(not err[0],'integer overflow')
                device(d.cuMemcpyDtoH,tmp.ctypes.data,x.value,8)
                print(i,int(tmp[0]),round(time.monotonic()-start,3),flush=True)
        with binary.open('xb') as f:
            for i in range(0,self.n,len(tmp)):
                size=min(len(tmp),self.n-i)
                device(d.cuMemcpyDtoH,tmp.ctypes.data,x.value+8*i,size*8)
                tmp[:size].tofile(f)
        print('potential',self.n,digest(binary),flush=True)
    def prepare(self):
        self.lin=np.array([(2-int(op>1),int(op>0),int(op==2)-int(op==3),*h)
            for op,h in (features(k,6,True) for k in self.key.tolist())],dtype=np.float64)
        d=self.d
        for p in self.pool[:2]:device(d.cuMemsetD32,p.value,0x3f800000,self.n)
        self.price=self.alloc(262144*4)
        self.totals=self.alloc((262144+65536)*8)
    def fitstep(self,v,cycles):
        d=self.d
        table=np.zeros(262144,dtype=np.float32)
        wt=np.exp(self.lin@v-self.lin[:,0]*math.log(2))
        table[self.key]=wt
        self.feed(self.price,table)
        a,b,x,y=self.pool
        start=time.monotonic()
        for i in range(cycles):
            device(d.cuMemsetD32,x.value,0,self.n)
            device(d.cuCtxSynchronize)
            self.passall('pairpass',self.price,a,b,x,y)
            a,b,x,y=x,y,a,b
            if i in (0,9,49) or (i+1)%100==0:print('power',i+1,round(time.monotonic()-start,2),flush=True)
        self.pool=a,b,x,y
        freq=np.empty(262144+65536,dtype='<f8')
        device(d.cuMemsetD32,self.totals.value,0,len(freq)*2)
        device(d.cuCtxSynchronize)
        self.passall('observe',a,b,self.totals)
        device(d.cuMemcpyDtoH,freq.ctypes.data,self.totals.value,freq.nbytes)
        val=wt*freq[self.key]/freq[262144:].sum()
        rho=val.sum()
        g=val@self.lin/rho
        require(np.isfinite(rho) and rho>0 and 1<=g[0]<=2,'non-finite numerical result')
        return math.log(rho),g
def seed():
    here=Path(__file__).resolve().parent
    s=json.loads((here/'pair65.json').read_text())
    p=json.loads((here/'h5b.json').read_text())
    zs=np.log(np.array([s['z'],s['zz']],float)/s['scale'])
    zp=np.log(np.array(p['z'],float)/p['scale'])
    avg=zs.sum(axis=0)-zp
    ext=np.zeros(16)
    # Pair lags and four-spin interactions of span six start close to zero.
    ext[:8]=avg[8:]*.5
    common=np.r_[avg,ext]
    t=math.log(.514)
    return np.r_[-.27475*t/2,t,math.log(1.0015),common,common]
def fit(gpu,record,count):
    if record.exists():raise FileExistsError(record)
    v=seed();prev=None;gpu.prepare()
    h=np.diag([2.,1.]+[1.01]*64)
    start=time.monotonic()
    for i in range(count):
        k=112 if i==0 else 62 if i<4 else 94
        f,g=gpu.fitstep(v,k)
        v[0]-=f/g[0]
        a=-2*v[0]/v[1]
        err=g[1:].copy();err[0]-=g[0]*a/2
        print('round',i,'time',round(time.monotonic()-start,2),'f',f,'rate',a,'grad',np.linalg.norm(err),flush=True)
        r=dict(i=i,score=a,log_rho=f,gradient=err.tolist(),values=v.tolist())
        with record.open('a') as f0:f0.write(json.dumps(r)+'\n')
        if prev is not None:
            s=v[1:]-prev[0];y=err-prev[1]
            if s@y>1e-20:
                t=np.eye(len(s))-np.outer(s,y)/(s@y)
                h=t@h@t.T+np.outer(s,s)/(s@y)
        prev=v[1:].copy(),err.copy()
        if np.linalg.norm(err)<1e-7 and abs(f)<1e-11:break
        move=-(h@err)
        rate=min(1,.05/max(abs(move).max(),1e-12))
        v[1:]+=rate*move;v[0]-=rate*(move@g[1:])/g[0]
if __name__=='__main__':
    mode,src,buf,p1,p2=sys.argv[1:]
    gpu=Streams(Path(src),Path(buf))
    try:
        if mode=='fit':fit(gpu,Path(p1),int(p2))
        elif mode=='strict':gpu.strict(Path(p1),Path(p2))
        else:raise ValueError(mode)
    finally:gpu.close()
