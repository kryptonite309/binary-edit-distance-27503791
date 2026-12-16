"""Small-file coherence and exponent checks. Replaying the graph is separate."""
from fractions import Fraction as Q
from pathlib import Path
import json, hashlib, re,sys
HERE=Path(__file__).resolve().parent
RECT=HERE/"rectangle"
sys.path.insert(0,str(RECT))
from audit import require,certify,short_alignment_bound,rational,support_set
from counterexamples import optimum,evaluate
from paired import block_bound
from powercheck import run

def read(file):return json.loads(file.read_bytes())

def graph(routes,words,geometry):
    g=routes;n=g["representatives"];m=g["accepted_edges"]
    require(g["lifted_states"]==2*n-1 and g["attempted_letters"]==8*n,"state count")
    require(sum(g["status_frequency"])==8*n and g["status_frequency"][0]==m,"attempt count")
    require(sum(g["degree_frequency"])==n and sum(g["run_frequency"])==n,"row count")
    require(sum(k*f for k,f in enumerate(g["degree_frequency"]))==m==sum(g["letter_accepted"]),"edge count")
    require(all(0<=c<=a for c,a in zip(g["letter_complemented"],g["letter_accepted"])),"normalization")
    if geometry:
        require(g["caps"]==geometry,"caps")
        for side in (0,1):
            freq=g[f"digit_frequencies_{side}"]
            require(sum(freq)==6*n and not any(freq[5+side:7]),"gap digits")
    h=words["max_each_length"]
    require(words["canonical_pairs"]==(2**(h+1)-1)**2 and
            words["equal_length_pairs"]==(4**(h+1)-1)//3,"finite string count")
    require(words["accepted_paths"]>=words["canonical_pairs"],"accepted path count")
    return n,m

def candidate(item,n,m,p):
    require(p==item["parameters"],"parameter identity")
    x,t=[rational(p[k],p["scale"]) for k in ("x","t")]
    rows=item["integer_check"]
    require(n==rows["rows"]==rows["strict_rows"] and m==rows["edges"],"all rows")
    require(rows["b"]==p["b"] and 1<=rows["potential_min"]<=rows["potential_max"]<=1<<60,"range")
    lo=rows["minimum_slack"];frac=rows["minimum_ratio"]
    ratio=Q(frac["slack"],frac["V"])
    require(0<lo["slack"]<=frac["slack"] and 0<ratio<=Q(lo["slack"],lo["V"]),"slack")
    require(4096*ratio//1==rows["floor_minimum_4096_ratio"],"ratio floor")
    require(0<=lo["row"]<n and 0<=frac["row"]<n,"row id")
    theta=1-ratio/(1<<p["b"])
    require(0<theta<1,"strict contraction")
    require(all(re.fullmatch("[a-f0-9]{64}",v) for v in item["sha256"].values()),"digest format")
    limits=[("direct",Q(1),Q(1)),("contraction",theta,Q(1))]
    if "longer_paths" in item:
        require(item["short_paths_360th_power"]==short_alignment_bound(),"ungapped estimate")
        require(Q(item["longer_paths"]["target"])<Q(11,40),"short paths domain")
        limits.append(("longer_paths",theta,Q(91,90)))
    if "canonical_longer_paths" in item:
        require(item["canonical_short_paths_1856th_power"]==block_bound(),"block constant")
        require(Q(item["canonical_longer_paths"]["target"])<Q(8,29),"block domain")
        limits.append(("canonical_longer_paths",theta,Q(65,64)))
    for key,z,f in limits:
        claim=Q(item[key]["target"])
        require(item[key]==certify(x,t,z,claim,f),"rational logarithm "+key)
    return item[limits[-1][0]]["target"]

def links():
    for path in [HERE/"README.md",HERE/"RUN.md",HERE/"INDEX.md",*RECT.glob("*.md")]:
        text=re.sub(r"```.*?```","",path.read_text(encoding="utf8"),flags=re.S)
        for ref in re.findall(r"\]\(([^)]+)\)",text):
            if ref.startswith("https:"):continue
            require((path.parent/ref).is_file(),"link "+ref)
        require(text.count("$$")%2==0 and text.count("$")%2==0,"math delimiters")

def verify():
    data=read(HERE/"results.json")
    n,m=graph(data["routes"],data["words"],None)
    require(len(data["negative_controls"])==10,"baseline controls")
    for h,steps in ((4,100),(5,640)):
        p=read(HERE/f"h{h}.json");record=data[f"h{h}"]
        require(record["integer_check"]["replayed_steps"]==steps,"replay record")
        require(record["weight_check"]["raw_types"]==data["routes"]["raw_keys"][h-4],"raw keys")
        candidate(record,n,m,p)
    require(data["h5"]["integer_check"]["nonpositive_rows"]==797019,"negative checkpoint")
    for h in (5,6):
        g=read(RECT/f"graph6{h}.json")
        n,m=graph(g["routes"],g["words"],[6,h])
        cert=read(RECT/f"certificate6{h}.json")
        require(len(g["graph_controls"])==7 and len(cert["certificate_controls"])==3,"negative controls")
        p=read(RECT/("pair65.json" if h==5 else "full66.json"))
        record=cert["certificate"]
        require(record["weights"]["labels"]==g["routes"]["raw_keys"],"label count")
        require(record["weights"]["masks"]==[sum(1<<j for j in s) for s in support_set(h)],"support order")
        target=candidate(record,n,m,p)
        print(f"6,{h} reported target",target)
    w=read(RECT/"weights66.json")
    require(w["weight_audit"]==record["weights"] and w["weights_sha256"]==record["sha256"]["weights"],
            "six-lag weights")
    require(w["rate"]==certify(rational(p["x"],p["scale"]),rational(p["t"],p["scale"]),
                              Q(1),Q(27503791,100000000)),"requested rate")
    for example in read(RECT/"counterexamples.json").values():
        x,y=example["X"],example["Y"]
        require(len(x)==len(y) and optimum(x,y)==(example["minimum_cost"],example["optimal"]),
                "equal-length truth")
        require(evaluate(x,y,example["accepted"])==evaluate(x,y,example["rival"])==example["accepted_cost"]
                and example["minimum_cost"]<example["accepted_cost"],"overacceptance")
    paths=[HERE/"results.json",RECT/"certificate65.json",RECT/"weights66.json",RECT/"certificate66.json"]
    require(read(RECT/"powers.json")==run(paths),"directed power intervals")
    links()
    manifest=HERE/"SHA256SUMS"
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            digest,name=line.split("  ",1)
            require(hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,"hash "+name)
    print("PASS small-file consistency, rational and power intervals. No large graph was read.")

if __name__=="__main__":verify()
