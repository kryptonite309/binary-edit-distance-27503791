"""Independent synthetic CSR controls. No large graph or certificate required."""
from pathlib import Path
from fractions import Fraction as Q
import json, os, random, struct, subprocess, sys, tempfile
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from audit import fromdigits, require
from verify import build

def dump(root,name,fmt,a):
    (root/(name+".bin")).write_bytes(struct.pack("<"+str(len(a))+fmt,*a))

def trial(root,programs,b,values,weights,edges,name):
    n=len(values)
    off=[0]
    to=[]
    tag=[]
    exact=[]
    for i,row in enumerate(edges):
        for k,j in row:
            tag.append(k);to.append(j)
        off.append(len(to))
        exact.append((values[i]<<b)-sum(weights[k]*values[j] for k,j in row))
    dump(root,"rows","I",off)
    dump(root,"row64","Q",off)
    dump(root,"to","I",to)
    dump(root,"symbols","H",tag)
    dump(root,"keys","I",list(range(len(weights))))
    dump(root,"weights","Q",weights)
    dump(root,"potential","Q",values)
    (root/"settings.txt").write_text(f"{b} 1 0\n")
    minimum=min(range(n),key=lambda i:exact[i])
    normalized=min(range(n),key=lambda i:Q(exact[i],values[i]))
    for prog in programs:
        proc=subprocess.run([prog,root,root],text=True,capture_output=True)
        if min(exact)<=0:
            require(proc.returncode==1 and "nonpositive slack" in proc.stderr,"negative row escaped")
            continue
        require(proc.returncode==0,proc.stderr)
        output=json.loads(proc.stdout)
        require(output["strict_rows"]==n and output["slack_below_V"]==sum(a<b for a,b in zip(exact,values)),name)
        for field,k in [("minimum_slack",minimum),("minimum_ratio",normalized)]:
            item=output[field]
            require(item["row"]==k and item["V"]==values[k] and fromdigits(item["slack_le30"])==exact[k],name)
    return dict(name=name,rows=n,min_slack=exact[minimum],ratio=str(Q(exact[normalized],values[normalized])),
                rejected=min(exact)<=0)

def check(folder):
    programs=[build(folder,"integer",HERE.parent),build(folder,"biginteger",HERE)]
    high=1<<60
    near=1<<50
    eight=[[(0,1)]*8,[(0,1)]]
    one=[[(0,1)],[]]
    cases=[trial(folder,programs,50,[high,(high>>3)-1],[near-1],eight,"eight high products"),
           trial(folder,programs,50,[high,high],[near-1],eight,"sum exceeds signed 64-bit"),
           trial(folder,programs,50,[1024,high-1],[1],one,"one unit slack"),
           trial(folder,programs,50,[1024,high],[1],one,"zero slack"),
           trial(folder,programs,50,[1023,high],[1],one,"negative slack"),
           trial(folder,programs,1,[2,3],[1],[[(0,1)],[(0,0),(0,1)]],"unit slack on two rows")]
    random_rows=0
    for seed in range(32):
        rng=random.Random(20261216+seed)
        n=127;b=34+(seed%17)
        v=[rng.randrange(high//2,high+1) for _ in range(n)]
        w=[rng.randrange(1,1<<(b-5)) for _ in range(8)]
        graph=[[(0,1)]+[(a,0) for a in range(1,8)]]
        for i in range(1,n):
            row=[(rng.randrange(8),i+1)] if i<n-1 else []
            row.extend((rng.randrange(8),rng.randrange(i+1)) for _ in range(rng.randrange(8)))
            graph.append(row)
        result=trial(folder,programs,b,v,w,graph,"seeded arithmetic")
        require(not result["rejected"],"unexpected random rejection")
        random_rows+=n
    return dict(checkers=["integer.cpp","biginteger.cpp"],fixtures=cases,
                generated_positive_matrices=32,generated_rows_per_checker=random_rows)

if __name__=="__main__":
    os.environ["OMP_NUM_THREADS"]="1"
    with tempfile.TemporaryDirectory(prefix="csr-tests-") as d:
        print(json.dumps(check(Path(d)),indent=2))
