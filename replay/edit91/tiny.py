"""A hand-sized test of the finite product identity. Standard library only.
At length three this enumerates all paths before minimizing. No lags or
compressed states. Not an all-length automaton check."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import prod
import json
def need(ok,msg):
    if not ok:raise ValueError(msg)
@lru_cache(None)
def programs(a,b):
    if not a and not b:return ('',)
    p=[]
    if a and b:p+=['0'+t for t in programs(a-1,b-1)]
    if a:p+=['1'+t for t in programs(a-1,b)]
    if b:p+=['2'+t for t in programs(a,b-1)]
    return tuple(p)
def decode(x,y,p):
    i=j=cost=0
    tokens=[]
    for a in p:
        if a=='0':
            tokens.append(x[i]+y[j])
            cost+=int(x[i]!=y[j]); i+=1; j+=1
        elif a=='1':
            tokens.append('D'+x[i])
            cost+=1;i+=1
        else:
            tokens.append('I'+y[j])
            cost+=1;j+=1
    need(i==len(x) and j==len(y),'missing bit')
    return cost,p,tuple(tokens)
def matrix(x,y):
    row=list(range(len(y)+1))
    for i,X in enumerate(x):
        prev=row
        row=[i+1]
        for j,Y in enumerate(y):
            row.append(min(prev[j+1]+1,row[j]+1,prev[j]+int(X!=Y)))
    return row[-1]
def walsh(word,m):
    total=0
    for k in range(m.bit_length(),len(word)+1):
        bits=int(word[:k],2)
        total+=(-1)**((bits&m).bit_count())
    return total
def run(n):
    p=json.loads(Path(__file__).with_name('full66.json').read_bytes())
    x,t,u=(Q(p[k],p['scale']) for k in ('x','t','u'))
    masks=[k for k in range(3,128,2) if k.bit_count()%2==0]
    zs=[[Q(z,p['scale']) for z in p[name]] for name in ('z','zz')]
    words=[''.join(w) for w in product('01',repeat=n)]
    m=len(words)**2
    hist=Counter()
    M=Q(1); F=[[0]*len(masks) for _ in range(2)]
    paths=set()
    example={}
    for a,b in product(words,repeat=2):
        best=min(decode(a,b,o) for o in programs(n,n))
        c,ops,tokens=best
        need(c==matrix(a,b),'distance')
        need(tokens not in paths,'collision')
        need(ops.count('1')==ops.count('2'),'unbalanced gaps')
        paths.add(tokens)
        price=(x/2)**(2*n)*t**c*u**(ops.count('1')-ops.count('2'))
        for j,w in enumerate([a,b]):
            for i,mask in enumerate(masks):
                inc=walsh(w,mask)
                F[j][i]+=inc
                price*=zs[j][i]**inc
        M*=price
        hist[c]+=1
        if (a,b)==('010','101'):example=dict(steps=tokens,cost=c,weight=str(price))
    need(all(path[:k] not in paths for path in paths for k in range(len(path))),'prefix')
    need(not any(v for z in F for v in z),'nonzero mean')
    cost_sum=sum(i*v for i,v in hist.items())
    need(M==(x/2)**(2*n*m)*t**cost_sum,'product cancellation')
    return dict(n=n,pairs=m,alignments_per_pair=len(programs(n,n)),distance_counts=dict(sorted(hist.items())),
        cost_sum=cost_sum,normalized_mean=str(Q(cost_sum,n*m)),all_64_sums_zero=True,
        no_prefix=True,product_identity=True,example=example)
if __name__=='__main__':
    print(json.dumps([run(n) for n in range(1,5)],indent=2))
