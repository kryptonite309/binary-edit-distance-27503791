"""Small witnesses for endpoint and rounding issues. Only local small.py is imported."""
from fractions import Fraction as F
from small import COLS, ROOT, cost, letter, norm, step, walk
import json

W=(2,2)
def sign(a,b):
    return 1 if a==b else -1

def edges():
    states=[ROOT]
    which={ROOT:0}
    arcs=[]
    for i,v in enumerate(states):
        for c in COLS:
            z=step(W,v,c)
            if z is None: continue
            nxt,_=norm(z)
            if nxt not in which:
                which[nxt]=len(states)
                states.append(nxt)
            # A={1,2}, S={0,1}. Every entry is read before normalization.
            h=[x[0] for x in v]
            new=letter(c)
            full=tuple(sign(a[-1],a[-2]) if bit and len(a)>=2 else 0 for a,bit in zip(h,new))
            anchor=tuple(sign(a[-1],bit) if bit and a else 0 for a,bit in zip(h,new))
            arcs.append((i,which[nxt],1+(c[0] in "01"),cost(c),full,anchor))
    return states,arcs

def classes(adj,full):
    key={}
    indexed=[]
    for i,j,l,d,a,b in adj:
        t=(l,d,*(a if full else b))
        indexed.append((i,j,key.setdefault(t,len(key))))
    return list(key),indexed

def prices(labels,B,x,t,c,d):
    out=[]
    for l,k,p,q in labels:
        raw=B*(x/2)**l * t**k * c**p * d**q
        out.append(-(-raw.numerator//raw.denominator))
    return out

def multiply(arcs,w,n,V):
    z=[0]*n
    for i,j,k in arcs: z[i]+=w[k]*V[j]
    return z

def certificate(p,passes,fail_h,pass_h):
    states,arcs=edges()
    n=len(states)
    result={"states":n,"arcs":len(arcs),"B":p[0],"x":str(p[1]),"t":str(p[2]),
            "zX":str(p[3]),"zY":str(p[4]),"u":1,"theta":1}
    B=p[0]
    for full in (True,False):
        name="complete" if full else "anchored"
        labels,idx=classes(arcs,full)
        w=prices(labels,*p)
        V=[2**32 if passes==name else 1]*n
        m=pass_h if passes==name else fail_h
        for _ in range(m):
            v=multiply(idx,w,n,V)
            V=[1+a//B for a in v] if passes==name else v
        z=multiply(idx,w,n,V)
        assert max(V)>0 and min(V)>=0
        sign=1 if passes==name else -1
        margins=[sign*(B*b-a) for a,b in zip(z,V)]
        if passes==name:
            assert min(V)>0 and min(margins)>0
        else:
            assert min(margins)>=0 and all(margins[i]>0 for i,t in enumerate(V) if t)
        good=min(r for r,a in zip(margins,V) if a)
        result[name]=dict(iterations=m,feasible=passes==name,
            positive=sum(a>0 for a in V),max_entry=max(V),minimum_margin_on_support=good,
            first_min=margins.index(good),degree_keys=len(labels),max_price=max(w),min_price=min(w))
    return result
def failure_of_exact_rescaling():
    p=("00","00","00","00")
    q=("00","11","00","00")
    state=walk(W,p)[1]
    assert state==walk(W,q)[1]
    def diff(cols):
        x=[letter(c)[0] for c in cols]
        chars=[sign(a,b) for a,b in zip(x,x[1:])]
        return sum(chars[1:])-sum(chars)
    assert (diff(p),diff(q))==(-1,1)
    return dict(first=p,second=q,final=state,log_ratios=[diff(p),diff(q)])
if __name__=="__main__":
    print(json.dumps({"early_boundary":failure_of_exact_rescaling(),
        "rounding":[certificate((32,F(113,100),F(1,4),F(5,4),F(4,5)),
                                "anchored",16,16),
                    certificate((64,F(6,5),F(1,6),F(5,4),F(4,5)),
                                "complete",16,16)]},indent=2))
