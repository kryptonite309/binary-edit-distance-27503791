"""Find accepted, noncanonical *equal-length* examples with fixed first and last runs."""
from pathlib import Path
import argparse, mmap, contextlib, json
from functools import lru_cache

def need(ok):
    if not ok:
        raise ArithmeticError

def optimum(x,y):
    @lru_cache(None)
    def walk(i,j):
        if i==len(x) and j==len(y):return 0,""
        out=[]
        for k,u,v in [("0",1,1),("1",1,0),("2",0,1)]:
            if i+u>len(x) or j+v>len(y):continue
            fee=int(k!="0" or x[i]!=y[j])
            cost,path=walk(i+u,j+v)
            out.append((fee+cost,k+path))
        return min(out)
    fee,ops=walk(0,0)
    return fee,"".join("MDI"[int(k)] for k in ops)

def evaluate(x,y,path):
    i=j=cost=0
    for op in path:
        need(op in "MDI")
        cost+=int(op!="M" or x[i]!=y[j])
        i+=op!="I"
        j+=op!="D"
    need(i==len(x) and j==len(y))
    return cost

def search(graph,span,w):
    with contextlib.ExitStack() as stack:
        def array(name,fmt):
            f=stack.enter_context(open(graph/(name+".bin"),"rb"))
            a=stack.enter_context(mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ))
            v=memoryview(a).cast(fmt)
            stack.callback(v.release)
            return v
        offset=array("row64","Q") if span==6 else array("rows","I")
        to=array("to","I")
        cls=array("symbols","H")
        key=array("keys","I")
        def advance(node,a):
            i,x,y,path=node
            flip=int((x or y or "0")[-1])
            for j in range(offset[i],offset[i+1]):
                z=key[cls[j]]
                k=z>>(2*span+4)
                b=(z if k==3 else z>>(span+2))&1
                if (2*k+b)^flip==a:
                    nx=x+str(a%2) if k!=3 else x
                    ny=y+str((a%2)^int(k==1)) if k!=2 else y
                    return to[j],nx,ny,path+("MMDI"[k])
            return None
        d=w+1
        node=(0,"","","")
        for c in [4]+[5]*w+[0]:
            node=advance(node,c)
            need(node)
        def finish(q,left):
            if not left:return q
            for a in (6,7):
                child=advance(q,a)
                if child:
                    r=finish(child,left-1)
                    if r:return r
        frontier=[node]
        for padding in range(19):
            for z in frontier:
                out=finish(z,d)
                if out:
                    i,x,y,path=out
                    dist,best=optimum(x,y)
                    need(len(x)==len(y) and dist<=2*d and path!=best)
                    # A lexicographically earlier equal-cost competitor simply
                    # takes the first match before, rather than after, d deletions.
                    rival="M"+"D"*d+"M"*padding+"I"*d
                    need(evaluate(x,y,path)==evaluate(x,y,rival)==2*d)
                    need(evaluate(x,y,best)==dist<2*d)
                    return dict(width_x=w,history=span,X=x,Y=y,accepted=path,rival=rival,optimal=best,
                                accepted_cost=2*d,minimum_cost=dist,destination=i)
            frontier=[p for q in frontier for a in (0,1) if (p:=advance(q,a))]
        raise ArithmeticError("bound on padding")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("graph",type=Path)
    ap.add_argument("history",type=int)
    ap.add_argument("width",type=int)
    p=ap.parse_args()
    print(json.dumps(search(p.graph,p.history,p.width),indent=2))
