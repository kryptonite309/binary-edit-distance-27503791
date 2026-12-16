"""Small independent tests of the 91a paper; stdlib only, no archive imports.

Words and alignment columns are printed left to right. A/D/I are ranked
diagonal/deletion/insertion. Buffers in this checker are oldest first.
Run as python -B small.py. Neither the recurrence nor these finite tests
constitute a proof for arbitrary lengths.
"""
import collections
import functools
import itertools
import json

COLS = "00 11 01 10 D0 D1 I0 I1".split()
OPS = "ADI"
ZERO = 1000000
EMPTY = "", 0, ()
ROOT = EMPTY, EMPTY
translation = str.maketrans("01","10")
def flip(x):
    return x.translate(translation)
def letter(c):
    return (c[1], "") if c[0]=="D" else (("",c[1]) if c[0]=="I" else tuple(c))
def op(c):
    return c[0] if c[0] in "DI" else "A"
def spell(cols):
    return tuple("".join(letter(c)[s] for c in cols) for s in (0,1))
def cost(c):
    return int(c[0]!=c[1])
def norm(state):
    x, y = state
    flag = (x[0] or y[0] or "0")[-1]=="1"
    if flag:
        return tuple((flip(h),r,f) for h,r,f in state), True
    return state, False

@functools.lru_cache(None)
def side(W, s, state, c):
    """Literal new slots as printed. Retain all finite offers for comparison."""
    h,R,F = state
    this,other = letter(c)[::1-2*s]
    K = len(h)
    f = (ZERO,) + F + (ZERO,)*(W-K+1)
    out = list([ZERO]*(W+2))
    offers = []
    def add(r, a, v):
        if v < ZERO//2:
            offers.append((r,a,v))
            out[r] = min(out[r],v)
    if this and other:
        run = 0
        e = cost(c)
        for r in range(W,0,-1):
            if r <= K:
                add(r,"m",2*((h[-r]!=other)-e)+(-1 if r<=R else f[r]))
            base = 0 if r==1 else (-s if r==R+1 else f[r-1])
            add(r,"b",4-2*e+base)
            add(r,"d",out[r+1])
    elif this:
        run = min(W,R+1)
        for r in range(run+1,W+1):
            add(r,"p",f[r-1])
    else:
        if R:
            return None, ()
        run = 0
        for r in range(W,-1,-1):
            add(r,"c",f[r])
            if r+1 <= K:
                add(r,"m",f[r+1]+2*(h[-r-1]!=other)-4)
            add(r,"d",out[r+1])
    if min(out)<0:
        assert min(out)==out[1 if this else 0]
        return None,tuple(offers)
    hh = (h+this)[-W:]
    K = len(hh)
    assert all(x==ZERO for x in out[1:run+1]+out[K+1:])
    vals = out[run+1:K+1]
    assert all(0<=x<=4*r for r,x in enumerate(vals,run+1))
    if vals:
        assert vals[0]<=4
        assert all(0<=b-a<=4+s for a,b in zip(vals,vals[1:]))
    return (hh,run,tuple(out[1:K+1])),tuple(offers)

def step(width,state,c):
    new = tuple(side(w,s,state[s],c)[0] for s,w in enumerate(width))
    return None if None in new else new

def walk(width,path):
    state,rep,cumulative = ROOT, ROOT, False
    labels = []
    for c in path:
        label = flip(c) if cumulative else c
        state = step(width,state,c)
        temp = step(width,rep,label)
        assert (state is None)==(temp is None)
        if state is None:
            return None
        rep,change = norm(temp)
        cumulative ^= change
        assert (rep,cumulative)==norm(state)
        labels.append(label)
    # Decode the representative labels without the path.
    decoded, bit, check = [], False, ROOT
    for label in labels:
        decoded.append(flip(label) if bit else label)
        check, delta = norm(step(width,check,label))
        bit ^= delta
    assert tuple(decoded)==tuple(path)
    return state,rep,tuple(labels)

def canonical(x,y,tie=False):
    """Full suffix table, with explicit operation-word comparison."""
    n,m=len(x),len(y)
    T={}
    for i in range(n,-1,-1):
        for j in range(m,-1,-1):
            if i==n and j==m:
                T[i,j]=(0,0,"",())
                continue
            candidates=[]
            def insert(a,b,c):
                d,g,w,p=T[a,b]
                candidates.append((d+cost(c),g+(op(c)!="A"),op(c)+w,(c,)+p))
            if i<n: insert(i+1,j,"D"+x[i])
            if j<m: insert(i,j+1,"I"+y[j])
            if i<n and j<m: insert(i+1,j+1,x[i]+y[j])
            T[i,j]=min(candidates,key=lambda z:(z[0],z[1] if tie else 0,z[2]))
    return T[0,0]

def words(n):
    return ["".join(v) for v in itertools.product("01",repeat=n)]

def closure(narrow,wide):
    """Explore ALL reachable synchronized node pairs at small widths."""
    q = collections.deque([(ROOT,ROOT)])
    paths = {(ROOT,ROOT):()}
    many = {}
    hits = collections.Counter()
    example,strict,accept=None,None,None
    while q:
        u,v = q.popleft()
        path = paths[u,v]
        if v in many and many[v][0]!=u and example is None:
            example={"one":many[v][1],"other":path,"narrow1":many[v][0],"narrow2":u,"wide":v}
        many[v]=u,path
        for s,w in enumerate(narrow):
            x,r,f = u[s]
            y,t,g = v[s]
            assert x==y[-w:] and r==min(t,w)
            assert len(f)==min(w,len(g))
            for i,h in enumerate(f):
                assert (h==ZERO)==(g[i]==ZERO)
                assert h>=g[i]
                if h>g[i]:
                    hits["improvements"]+=1
                    if strict is None: strict=dict(path=path,side=s,r=i+1,small=h,large=g[i])
        for c in COLS:
            a=step(narrow,u,c)
            b=step(wide,v,c)
            assert (a is None)==(step(narrow,tuple((flip(h),r,f) for h,r,f in u),flip(c)) is None)
            assert (b is None)==(step(wide,tuple((flip(h),r,f) for h,r,f in v),flip(c)) is None)
            if b is None:
                if a is not None:
                    hits["narrow_only"]+=1
                    if accept is None: accept=path+(c,)
                continue
            assert a is not None
            a,t=norm(a)
            b,r=norm(b)
            assert r==t
            hits["paired_arcs"]+=1
            if (a,b) not in paths:
                q.append((a,b))
                paths[a,b]=path+(c,)
    # On the fixed grid 1/64 use integer charges 1..4 for surviving
    # columns, and a nonconstant positive arbitrary narrow certificate.
    def value(state):
        return 30+sum(sum(0 if f==ZERO else f for f in zz)+h.count("1") for h,_,zz in state)
    low={}
    for u,v in paths:
        low[v]=min(low.get(v,10**9),value(u))
    opposite={}
    for u,v in paths:
        if low[v]==value(u):
            opposite[v]=u
    def row(W,s,fun):
        return 64*fun(s)-sum((1+i%4)*fun(norm(t)[0]) for i,c in enumerate(COLS)
                                if (t:=step(W,s,c)) is not None)
    slacks=[]
    for v,u in opposite.items():
        wide_slack=row(wide,v,lambda b:low[b])
        narrow_slack=row(narrow,u,value)
        assert wide_slack>=narrow_slack>0
        slacks.append(wide_slack)
    return dict(narrow=narrow,wide=wide,pairs=len(paths),representatives=len(many),
                multiple=len(paths)-len(many),first_collision=example,first_strict=strict,
                first_narrow_only=accept,minimum_lifted_slack=min(slacks),**hits)

def witness_step(width,path,state,witnesses,c,counts):
    """Derive every offer by constructing the actual competing words.

    No score-update formula is used to price them. We spell, reprice,
    compare first differing operations, and complete every competing word.
    """
    actual=path+(c,)
    new_words=spell(actual)
    op_actual="".join(map(op,actual))
    price=sum(map(cost,actual))
    next_state,next_witness=[],[]
    counts["letters"]+=1
    for s,W in enumerate(width):
        h,R,_=state[s]
        assert h==spell(path)[s][-W:]
        gap="DI"[s]
        assert R==min(W,len(op_actual[:-1])-len(op_actual[:-1].rstrip(gap)))
        own,other=letter(c)[::1-2*s]
        expected,ref=side(W,s,state[s],c)
        if not own and R:
            improved=path[:-1]+("".join(a+b for a,b in zip(letter(path[-1]),letter(c))),)
            assert spell(improved)==new_words and sum(map(cost,improved))<price
            assert expected is None
            counts["adjacent"]+=1
            next_state.append(None)
            continue
        values={}
        best={}
        choices=[]
        def consider(r,kind,Q):
            # Check an established disagreement before completing the lag.
            got=spell(Q)
            assert got[1-s]==new_words[1-s]
            assert got[s]==new_words[s][:len(new_words[s])-r]
            raw="".join(map(op,Q))
            assert any(a!=b for a,b in zip(raw,op_actual))
            eps=int(raw<op_actual)
            q_completed=Q+tuple(gap+b for b in new_words[s][len(got[s]):])
            assert spell(q_completed)==new_words
            full=sum(map(cost,q_completed))
            score=2*(full-price)-eps
            assert (score<0)==((full,"".join(map(op,q_completed)))<(price,op_actual))
            choices.append((r,kind,score))
            counts["word_offers"]+=1
            counts["earlier"]+=eps
            counts["negative"]+=int(score<0)
            if r not in best or score<best[r]:
                best[r],values[r]=score,Q
        def diag(Q,b):
            return Q+((other+b) if s else (b+other),)
        old=witnesses[s]
        for r in range(W,-1,-1):
            if own and other:
                if r==0: break
                if r<=R:
                    consider(r,"m",diag(path[:-r],h[-r]))
                elif r in old:
                    consider(r,"m",diag(old[r],h[-r]))
                if r==1:
                    consider(r,"b",path+("ID"[s]+other,))
                elif r==R+1:
                    consider(r,"b",path[:-R]+("ID"[s]+other,))
                elif r-1 in old:
                    consider(r,"b",old[r-1]+("ID"[s]+other,))
            elif own:
                if r-1 in old: consider(r,"p",old[r-1])
                continue
            else:
                if r in old: consider(r,"c",old[r]+(c,))
                if r+1 in old: consider(r,"m",diag(old[r+1],h[-r-1]))
            if r+1 in values: consider(r,"d",values[r+1]+(gap+new_words[s][-r-1],))
        assert sorted(choices)==sorted(ref),(path,c,s,choices,ref)
        assert (expected is None)==any(z<0 for z in best.values())
        if expected is not None:
            values.pop(0,None)
            assert {r:v for r,v in enumerate(expected[2],1) if v!=ZERO}=={
                r:best[r] for r in values}
        next_state.append(expected)
        next_witness.append(values)
    if None in next_state:
        counts["rejected"]+=1
        return None
    counts["accepted"]+=1
    return tuple(next_state),tuple(next_witness)

def witness_suite(width,depth=4):
    counter=collections.Counter()
    def visit(path,state,ws):
        if len(path)==depth: return
        for c in COLS:
            v=witness_step(width,path,state,ws,c,counter)
            if v is not None:
                visit(path+(c,),*v)
    visit((),ROOT,({},{}))
    # Stress saturated runs, either side silent, and tight difference 5.
    extra=[("00","I1","00"),("11","11","11"),
           ("D0",)*8+("11",),("I1",)*8+("00",),
           ("00",)*8+("I1",)*8+("00",),("11",)*8+("D0",)*8+("11",),
           ("D0",)+("D1",)*6+("00",), ("I0",)+("I1",)*5+("00",)]
    for seq in extra:
        path,state,ws=(),ROOT,({},{})
        for c in seq:
            pair=witness_step(width,path,state,ws,c,counter)
            if pair is None: break
            path,state,ws=path+(c,),*pair
    return dict(width=width,depth=depth,**counter)

def selections(widths,nmax):
    allwords=sum((words(n) for n in range(nmax+1)),[])
    counts=collections.Counter()
    for x in allwords:
        for y in allwords:
            d,g,w,p=canonical(x,y)
            counts["pairs"]+=1
            assert spell(p)==(x,y)
            assert sum(map(cost,p))==d and "".join(map(op,p))==w
            for width in widths:
                test=walk(width,p)
                assert test is not None,(x,y,p,width)
                counts["walks"]+=1
    count,_,w,p=canonical("0010011","1001100")
    count2,_,t,_=canonical("0010011","1001100",True)
    assert count==count2==4 and w=="DDAAAAAII" and t=="IAAAAAAD"
    assert walk((3,3),("00","I1","00"))[0][1][2]==(1,3,8)
    for width,prefix in [((6,5),("I0",)+("I1",)*5),((6,6),("D0",)+("D1",)*6)]:
        path=prefix+("00",)
        assert walk(width,path) is not None
        assert canonical(*spell(path))[3]!=path
    # Wrong final flip: update the flag by the normalization of the ACTUAL
    # successor, even though that flag already includes the old flip.
    original=("11","11","11")
    rep=walk((2,2),original)[2]
    assert rep==("11","00","00")
    decoded=[]
    state,acc=ROOT,False
    for c in rep:
        raw=flip(c) if acc else c
        decoded.append(raw)
        state=step((2,2),state,raw)
        acc ^= norm(state)[1]
    assert tuple(decoded)!=original
    return dict(nmax=nmax,**counts,lex=w,gaps_before_lex=t,wrong_toggle=decoded,
                correct=original,source_labels=rep)

def parity(word,mask):
    return -1 if (word & mask).bit_count() % 2 else 1
def totals(word,n,masks):
    return [sum(parity(word >> (n-1-k),m) for k in range(m.bit_length()-1,n))
            for m in masks]
def walsh(H):
    # Character basis, early and late windows, exact Gram matrix,
    # and two directed rescalings, tested in integers.
    even=[m for m in range(1,1<<(H+1)) if m.bit_count()%2==0]
    supports=[m for m in even if m%2]
    assert len(supports)==2**(H-1)
    counter=collections.Counter()
    for n in range(H+3):
        rows=[totals(w,n,supports) for w in range(1<<n)]
        for a,m in enumerate(supports):
            assert sum(r[a] for r in rows)==0
            for b,p in enumerate(supports[:a+1]):
                inner=sum(r[a]*r[b] for r in rows)
                assert inner==((1<<n)*max(0,n+1-m.bit_length()) if a==b else 0)
                counter["gram_cells"]+=1
        for w,row in enumerate(rows):
            comp=(1<<n)-1-w
            assert row==rows[comp]
            for m in even:
                a=(m&-m).bit_length()-1
                mask=m>>a
                kmax=mask.bit_length()-1
                coeff=row[supports.index(mask)]
                complete=sum(parity(w>>r,m) for r in range(n-H))
                # number of omitted terms, including the n < H case
                assert abs(coeff-complete)<=max(0,min(n,H)-kmax)
                counter["translated_windows"]+=1
    for size in range(H+1):
        for w in range(1<<size):
            for bit in range(2):
                for m in even:
                    a=(m&-m).bit_length()-1
                    S=m>>a
                    cur=w*2+bit
                    before=sum(parity(w>>r,S) for r in range(a)
                               if size>=r+S.bit_length())
                    after=sum(parity(cur>>r,S) for r in range(a)
                              if size+1>=r+S.bit_length())
                    full=parity(cur,m) if size==H else 0
                    anchored=parity(cur,S) if size+1>=S.bit_length() else 0
                    eta=full-anchored-before+after
                    R=int(size<H)
                    assert abs(eta)<=R
                    assert full-anchored+after<=before+R
                    assert anchored-full-after<=-before+R
                    # Recover post-update D from the *truncated*, possibly
                    # complemented, buffer with the capped history length.
                    for state in (cur% (1<<H), ((1<<min(H,size+1))-1)^(cur%(1<<H))):
                        assert after==sum(parity(state>>r,S) for r in range(a)
                                         if min(H,size+1)>=r+S.bit_length())
                    counter["rescalings"]+=2
                    counter["early_errors"]+=int(bool(eta))
    return dict(H=H,dimension=len(supports),**counter)

if __name__=="__main__":
    widths=[(1,1),(1,2),(2,1),(3,3),(6,5),(6,6)]
    # The closures include both possible asymmetric extensions.
    pairs=[((1,1),(2,1)),((1,1),(1,2)),((1,1),(2,2)),((2,2),(3,2))]
    result=dict(selection=selections(widths,5),
                witnesses=[witness_suite(w) for w in widths],
                synchronization=[closure(a,b) for a,b in pairs],
                characters=[walsh(H) for H in range(1,7)])
    print(json.dumps(result,indent=2))
