"""Experimental search only. Exact verification is carried out separately."""
from pathlib import Path
import numpy as np,sys,time,math,json,ctypes as C
from device import GPU,device,P,addr
from weight_pair import DEFAULT,features
BASE=Path(__file__).resolve().parent
class Solver:
    def __init__(self,folder,span):
        t=GPU('search.cu',b'mv')
        self.m=t;self.d=d=t.d;self.storage=[];self.span=span
        self.fn={k:device(d.cuModuleGetFunction,t.mod,k.encode()) for k in ['mv','dual','gradient','rescale']}
        self.n=(folder/'rows.bin').stat().st_size//4-1
        self.args=[C.c_int(self.n)]
        for a,tp in zip(['rows','to','symbols'],['<u4','<u4','<u2']):
            self.args.append(self.put(np.fromfile(folder/(a+'.bin'),tp)))
        self.raw=np.fromfile(folder/'keys.bin','<u4')
        assert len(self.raw)<8191
        self.w=self.alloc(self.raw.size*8)
        self.sum=self.alloc(128*8192*8)
        ones=np.ones(self.n,dtype=np.float64)
        self.f=self.put(ones);self.g=self.put(ones);self.tmp=self.alloc(self.n*8)
        self.stats=[]
        for key in self.raw.tolist():
            op,h=features(key,span,True)
            self.stats.append((2-int(op>=2),int(op>0),int(op==2)-int(op==3),*h))
        self.stats=np.array(self.stats,dtype=float)
        print('GPU',t.meta,'states',self.n,'variables',self.stats.shape[-1],flush=True)
    def alloc(self,sz):
        z=device(self.d.cuMemAlloc,int(sz));self.storage.append(z);return P(int(z))
    def put(self,a):
        z=self.alloc(a.nbytes)
        device(self.d.cuMemcpyHtoD,z.value,a.ctypes.data,a.nbytes)
        return z
    def launch(self,key,*args):
        argv=(P*len(args))(*(addr(x) for x in args))
        device(self.d.cuLaunchKernel,self.fn[key],(self.n+127)//128,1,1,128,1,1,0,self.m.stream,addr(argv),0)
    def zero(self,buff,n):
        device(self.d.cuMemsetD32Async,buff.value,0,2*n,self.m.stream)
    def measure(self,par,k):
        # Left and right power iteration, with warm starts between calls.
        d=self.d
        logw=self.stats@par-self.stats[:,0]*math.log(2.)
        weights=np.exp(logw)
        device(d.cuMemcpyHtoD,self.w.value,weights.ctypes.data,weights.nbytes)
        for _ in range(k):
            self.launch('mv',*self.args,self.w,self.f,self.tmp)
            self.f,self.tmp=self.tmp,self.f
            self.zero(self.tmp,self.n)
            self.launch('dual',*self.args,self.w,self.g,self.tmp)
            self.g,self.tmp=self.tmp,self.g
        self.zero(self.sum,128*8192)
        self.launch('gradient',*self.args,self.g,self.f,self.sum)
        device(d.cuStreamSynchronize,self.m.stream)
        a=np.empty((128,8192),dtype=np.float64)
        device(d.cuMemcpyDtoH,a.ctypes.data,self.sum.value,a.nbytes)
        a=a.sum(axis=0)
        y=weights*a[:len(weights)]/a[-1]
        rho=y.sum()
        grad=y@self.stats/rho
        scale=(self.n/a[-1])**.5
        self.launch('rescale',self.args[0],self.f,self.g,C.c_double(scale),C.c_double(scale))
        device(d.cuStreamSynchronize,self.m.stream)
        return math.log(rho),grad
    def close(self):
        for b in self.storage:device(self.d.cuMemFree,b)
        self.m.close()
def from_params(p):
    return np.log([v/p['scale'] for v in (p['x'],p['t'],p['u'],*p['z'],*p.get('zz',p['z']))])
def discrete(v,k=400,b=48,scale=10**14):
    x,t,u,*z=np.rint(np.exp(v)*scale).astype('int64').tolist()
    return dict(H=5,W=[6,5],b=b,steps=k,initial=2**52,x=x,t=t,u=u,z=z[:16],zz=z[16:],scale=scale)
def solve(where,span,p,num,out):
    first=time.monotonic()
    v=from_params(p)
    if span!=5 or len(v)!=35:raise ValueError('need 35 parameters for two arms')
    # Solve log rho = 0 for log x, maximize a at that root.
    opt=Solver(Path(where),span)
    prec=np.diag([2.,1.]+[1.01]*(len(v)-3))
    prev=None
    try:
        for i in range(num):
            k=220 if i==0 else 105 if i<=3 else 150
            f,g=opt.measure(v,k)
            v[0]-=f/g[0]
            a=-2*v[0]/v[1]
            err=g[1:].copy();err[0]-=g[0]*a/2
            print(i,round(time.monotonic()-first,2),f,a,'gnorm',np.linalg.norm(err),np.round(err,9).tolist(),flush=True)
            row=dict(index=i,score=a,loss=f,gradient=err.tolist(),parameters=v.tolist(),spec=discrete(v))
            with out.open('a') as fp:fp.write(json.dumps(row)+'\n')
            if prev is not None:
                s=v[1:]-prev[0]
                y=err-prev[1]
                if s@y>1e-24:
                    u=np.eye(len(s))-np.outer(s,y)/(s@y)
                    prec=u@prec@u.T+np.outer(s,s)/(s@y)
            prev=v[1:].copy(),err.copy()
            if np.linalg.norm(err)<5e-10 and abs(f)<1e-13:break
            update=-prec@err
            chosen=np.clip(.05/max(abs(update).max(),1e-12),0.,1.)
            v[1:]+=chosen*update
            v[0]-=chosen*(update@g[1:])/g[0]
    finally:
        opt.close()
if __name__=='__main__':
    name,span,num,out=sys.argv[1:5]
    p=json.loads(Path(sys.argv[5]).read_text()) if len(sys.argv)>5 else DEFAULT
    if Path(out).exists():raise FileExistsError(out)
    solve(name,int(span),p,int(num),Path(out))
