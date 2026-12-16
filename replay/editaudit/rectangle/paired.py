"""Check all rounded weights and cross-check selected integer rows in Python."""
import contextlib, hashlib, json, os, struct, sys, tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from audit import Q, certify, digest, fromdigits, logpos, rational, require, short_alignment_bound, spin, support_set

@contextlib.contextmanager
def as_solution(folder,vector):
    # All symlinks are inside the verifier's temporary directory.
    with tempfile.TemporaryDirectory(prefix="rect-vector-") as name:
        out=Path(name)
        for target,src in [("weights.bin","weights.bin"),("settings.txt","settings.txt"),("potential.bin",vector)]:
            (out/target).symlink_to((folder/src).resolve(strict=True))
        yield out

def signatures(code,h,supports,paired):
    """Read an edge class from the literal bits, including its two sentinels."""
    hbits=h+2
    word=f"{code:0{2*hbits+2}b}"
    require(len(word)==2*hbits+2,"oversize edge key")
    op=int(word[:2],2)
    left=word[2:2+hbits].lstrip("0")
    right=word[2+hbits:].lstrip("0")
    require(len(left)!=1 and len(right)!=1 and (left or right),"history sentinel")
    a,b=left[1:],right[1:]
    require(op==(3 if not a else 2 if not b else int(a[-1]!=b[-1])),"operation disagrees with bits")
    z1=[spin(a,s) for s in supports]
    z2=[spin(b,s) for s in supports]
    signs=z1+z2 if paired else [a+b for a,b in zip(z1,z2)]
    return op,signs

def weights(graph,solution,p):
    h=p["H"]
    require((p["W"],h) in (([6,5],5),([6,6],6)) and 1<=p["b"]<=50,"geometry or precision")
    supports=support_set(h)
    paired="zz" in p
    parts=[p["z"]]+([p["zz"]] if paired else [])
    require(all(len(v)==len(supports) for v in parts),"number of features")
    q=lambda z:rational(z,p["scale"])
    x,t,u=q(p["x"]),q(p["t"]),q(p["u"])
    tilts=[q(v) for group in parts for v in group]
    require(x>1 and 0<t<1 and u>0 and min(tilts)>0,"factor domain")
    keys=[a for a, in struct.iter_unpack("<I",(graph/"keys.bin").read_bytes())]
    values=[a for a, in struct.iter_unpack("<Q",(solution/"weights.bin").read_bytes())]
    require(len(keys)==len(set(keys))==len(values),"keys")
    unique={};raw=hashlib.sha256()
    for k,v in zip(keys,values):
        op,signs=signatures(k,h,supports,paired)
        ell=2 if op<=1 else 1
        num,den=1<<p["b"],2**ell
        for base,exp in [(x,ell),(t,int(op!=0)),(u,(0,0,1,-1)[op]),*zip(tilts,signs)]:
            a,b=base.numerator,base.denominator
            if exp<0:a,b=b,a
            num*=a**abs(exp);den*=b**abs(exp)
        require(0<v<1<<p["b"] and (v-1)*den<num<=v*den,f"wrong rounded value for {k}")
        radix=3 if paired else 5
        signature=op*radix**len(signs)+sum((radix//2+s)*radix**i for i,s in enumerate(reversed(signs)))
        if signature not in unique:
            raw.update(signature.to_bytes(16 if h==6 else 8,"little"))
            raw.update(v.to_bytes(8,"little"))
            unique[signature]=v
        require(unique[signature]==v,"monomial mismatch")
    settings=list(map(int,(solution/"settings.txt").read_text().split()))
    require(settings==[p["b"],p["initial"],p["steps"]],"candidate metadata")
    return dict(separate_arms=paired,masks=[sum(1<<j for j in s) for s in supports],
                labels=len(keys),monomials=len(unique),min_u=min(values),max_u=max(values),
                monomial_sha256=raw.hexdigest()),x,t

def samples(graph,solution,p,rows):
    width="Q" if p["H"]==6 else "I"
    key="row64" if width=="Q" else "rows"
    n=rows["rows"]
    require(rows["b"]==p["b"] and n==rows["strict_rows"] and n*8==(solution/"potential.bin").stat().st_size,
            "candidate shape")
    require((n+1)*struct.calcsize(width)==(graph/(key+".bin")).stat().st_size,"row count")
    selected={0,1,2,n-1}
    selected.update((901551593*i+10207*i*i)%n for i in range(1024))
    for k in ("minimum_slack","minimum_ratio"):
        obj=rows[k]
        obj["slack"]=fromdigits(obj.pop("slack_le30"))
        selected.add(obj["row"])
    def read(file,fmt,index,count):
        file.seek(struct.calcsize(fmt)*index)
        size=struct.calcsize(fmt)*count
        return struct.unpack(f"<{count}{fmt}",file.read(size))
    with contextlib.ExitStack() as session:
        def fetch(root,key):
            return session.enter_context(open(root/(key+".bin"),"rb"))
        offsets=fetch(graph,key)
        destinations=fetch(graph,"to")
        classes=fetch(graph,"symbols")
        values=fetch(solution,"potential")
        u=[v for v, in struct.iter_unpack("<Q",(solution/"weights.bin").read_bytes())]
        exact={}
        for i in sorted(selected):
            lo,hi=read(offsets,width,i,2)
            require(0<=lo<=hi<=rows["edges"] and hi-lo<=8,"row limits")
            targets=read(destinations,"I",lo,hi-lo)
            tags=read(classes,"H",lo,hi-lo)
            vi,=read(values,"Q",i,1)
            right=sum(u[c]*read(values,"Q",j,1)[0] for c,j in zip(tags,targets))
            slack=(vi<<p["b"])-right
            require(slack>0,"Python exact row")
            exact[i]=(vi,slack)
    for k in ("minimum_slack","minimum_ratio"):
        obj=rows[k]
        require(exact[obj["row"]]==(obj["V"],obj["slack"]),"worst row arithmetic")
    q=rows["minimum_ratio"]
    ratio=Q(q["slack"],q["V"])
    require(all(s>=rows["minimum_slack"]["slack"] and s>=ratio*v for v,s in exact.values()),"minimum")
    rows["python_spot_rows"]=len(exact)
    rows["floor_minimum_4096_ratio"]=4096*ratio//1
    return 1-ratio/(1<<p["b"])

def threshold(x,t,theta,factor):
    lo=(2*logpos(x)[0]+factor*logpos(1/theta)[0])/logpos(1/t)[1]
    a=Q(lo*10**15//1,10**15)
    return certify(x,t,theta,a,factor)

def block_bound():
    K=Q(2,3)+Q(1,47)
    require(K==Q(97,141), "gap block generating function")
    alpha=Q(3)**512*K**1827*Q(64)**29
    require(alpha<1, "short canonical paths")
    from audit import decimal_interval
    return decimal_interval(alpha,alpha)

def audit(graph,solution,p,rows):
    info,x,t=weights(graph,solution,p)
    theta=samples(graph,solution,p,rows)
    require(0<theta<1,"contraction")
    labels=["states","to","symbols","keys"]+(["row64"] if p["H"]==6 else ["rows","receipt"])
    hashes={n:digest(graph/(n+".bin")) for n in labels}
    hashes.update({n:digest(solution/(n+".bin")) for n in ("weights","potential")})
    result=dict(parameters=p,sha256=hashes,weights=info,integer_check=rows,
                direct=threshold(x,t,Q(1),Q(1)),contraction=threshold(x,t,theta,Q(1)))
    more=threshold(x,t,theta,Q(91,90))
    if Q(more["target"])<Q(11,40):
        result.update(short_paths_360th_power=short_alignment_bound(),longer_paths=more)
    canonical=threshold(x,t,theta,Q(65,64))
    if Q(canonical["target"])<Q(8,29):
        result.update(canonical_short_paths_1856th_power=block_bound(),canonical_longer_paths=canonical)
    return result
