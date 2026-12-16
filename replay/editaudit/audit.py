"""Exact label weights, graph and vector digests, certificate checks. Python 3.10+."""
from pathlib import Path
from fractions import Fraction as Q
import argparse, collections, hashlib, json, struct, subprocess

def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(1 << 20):
            h.update(block)
    return h.hexdigest()

def logpos(y, count=170):
    """Bound log(y), y >= 1, using -log(1-v) and its positive tail."""
    require(y >= 1, "log domain")
    v = 1 - 1/y
    term, lo = v, Q(0)
    for i in range(1, count+1):
        lo += term/i
        term *= v
    return lo, lo + term/((count+1)*(1-v))

def decimal_interval(a,b,digits=25):
    scale = 10**digits
    def fmt(x):
        return ('-' if x < 0 else '') + f'{abs(x)//scale}.{abs(x)%scale:0{digits}d}'
    return [fmt(a*scale//1),fmt(-(-b*scale//1))]

def certify(x,t,theta,claim,factor=Q(1)):
    xlo,xhi = logpos(x)
    tlo,thi = logpos(1/t)
    clo,chi = logpos(1/theta)
    dlo,dhi = 2*xlo + factor*clo, 2*xhi + factor*chi
    require(dlo - claim*thi > 0, "target too large")
    return dict(target=str(claim), gap=decimal_interval(dlo-claim*thi,dhi-claim*tlo),
                rate=decimal_interval(dlo/thi,dhi/tlo), theta=str(theta), path_length_factor=str(factor))

def spin(word, support):
    if len(word) <= max(support):
        return 0
    val = 1
    for offset in support:
        val *= 1 - 2*int(word[-1-offset])
    return val

def support_set(h):
    # Enumerate subsets containing the new bit. Every additional support
    # offset is included explicitly; only odd-sized subsets of past bits enter.
    import itertools
    offsets = list(range(1,h+1))
    return sorted([(0,)+prior for size in range(1,h+1,2)
                   for prior in itertools.combinations(offsets,size)],
                  key=lambda s: sum(2**i for i in s))

def arcrule(code, supports, h):
    cls, pair = divmod(code, 16384)
    a,b = divmod(pair,128)
    def unpack(k):
        if not k:
            return ''
        word = bin(k)[3:]
        require(1 <= len(word) <= h+1,"invalid history")
        return word
    left,right = unpack(a),unpack(b)
    require(left or right,"empty column")
    expected = (3 if not left else 2 if not right else int(left[-1] != right[-1]))
    require(cls == expected,"word and operation disagree")
    signs = tuple(spin(left,s)+spin(right,s) for s in supports)
    return cls, signs

def rational(v,scale):
    require(type(v) is int or (type(v) is list and len(v)==2 and all(type(t) is int for t in v)),
            "integer or rational pair needed")
    return Q(*v) if type(v) is list else Q(v,scale)

def ceilings(p, graph, solution):
    H = p["H"]
    require(p["W"]==5 and H in (4,5) and 1 <= p["b"] <= 50,"parameters")
    supports = support_set(H)
    x,t,u = (rational(p[k], p["scale"]) for k in ("x","t","u"))
    z = [rational(v,p["scale"]) for v in p["z"]]
    require(len(z)==len(supports)==2**(H-1) and x>1 and 0<t<1 and u>0 and min(z)>0,
            "parameter domain")
    params = [x,t,u]+z
    keys = [v for v, in struct.iter_unpack("<I",(graph/"keys.bin").read_bytes())]
    weights = [v for v, in struct.iter_unpack("<Q",(solution/"weights.bin").read_bytes())]
    require(len(set(keys))==len(keys)==len(weights),"dictionary count")
    monograms = {}
    known = hashlib.sha256()
    for key, given in zip(keys, weights):
        c, increments = arcrule(key, supports, H)
        ell = 2 if c < 2 else 1
        exponents = [ell, int(c!=0), (0,0,1,-1)[c], *increments]
        top, bottom = 1 << p["b"], 1 << ell
        for exponent, num in zip(exponents, params):
            a, b = num.numerator,num.denominator
            if exponent < 0:
                a,b = b,a
            for _ in range(abs(exponent)):
                top *= a
                bottom *= b
        require(0<given<1<<p["b"] and (given-1)*bottom<top<=given*bottom,
                f"inexact ceiling for key {key}")
        signature = c*5**len(increments) + sum(
            (v+2)*5**i for i,v in enumerate(reversed(increments)))
        if signature not in monograms:
            monograms[signature] = given
            known.update(struct.pack("<QQ",signature,given))
        require(monograms[signature]==given, "monomial index collision")
    require(list(map(int,(solution/"settings.txt").read_text().split()))
            ==[p["b"],p["initial"],p["steps"]],"settings mismatch")
    return dict(masks=[sum(2**i for i in s) for s in supports],
                raw_types=len(keys), monomials=len(monograms), legacy_weights_sha256=known.hexdigest(),
                u_min=min(weights), u_max=max(weights)),x,t

def short_alignment_bound():
    # See README. Cost threshold <=11/40 and at most n/90 gaps per arm.
    r = Q(8,3)**99 * Q(11,16)**360 * Q(90,89)**720 * Q(9*89**2,44)**4
    require(r < 1, "short path constant")
    return decimal_interval(r,r)

def fromdigits(limbs):
    require(len(limbs)==4 and all(type(k) is int and 0<=k<1<<30 for k in limbs),"digits")
    return sum(k<<(30*i) for i,k in enumerate(limbs))

def challenge(graph,solution,p,rows):
    import contextlib, mmap
    with contextlib.ExitStack() as session:
        def arr(folder,key,kind):
            src = session.enter_context(open(folder/(key+".bin"), "rb"))
            mem = session.enter_context(mmap.mmap(src.fileno(),0,access=mmap.ACCESS_READ))
            view = memoryview(mem).cast(kind)
            session.callback(view.release)
            return view
        v,u = arr(solution,"potential","Q"),arr(solution,"weights","Q")
        off,tag,to = arr(graph,"rows","I"),arr(graph,"symbols","H"),arr(graph,"to","I")
        require(len(v)==rows["rows"]==len(off)-1 and rows["edges"]==len(tag)==len(to)
                and rows["strict_rows"]==len(v) and rows["b"]==p["b"], "input shape")
        samples = {0,1,2,3,len(v)-1}
        samples.update((37945651*i+7*i*i)%len(v) for i in range(1019))
        for k in ("minimum_slack","minimum_ratio"):
            item = rows[k]
            item["slack"] = fromdigits(item.pop("slack_le30"))
            samples.add(item["row"])
        slack = {}
        for i in sorted(samples):
            computed = sum(v[to[j]]*u[tag[j]] for j in range(off[i],off[i+1]))
            slack[i] = (v[i] << p["b"]) - computed
            require(slack[i]>0, f"Python row {i}")
        for k in ("minimum_slack","minimum_ratio"):
            item = rows[k]
            row = item["row"]
            require(v[row]==item["V"] and slack[row]==item["slack"], "row disagreement")
        require(all(slack[i]>=rows["minimum_slack"]["slack"] for i in samples),"minimum slack")
        worst = rows["minimum_ratio"]
        ratio = Q(worst["slack"],worst["V"])
        require(all(slack[i]>=ratio*v[i] for i in samples), "minimum ratio")
        if rows.get("nonpositive_rows"):
            total = fromdigits(rows.pop("nonpositive_row_sum_le30"))
            rows.update(first_bad_sum=total,first_bad_slack=(rows["V_before"]<<p["b"])-total)
            require(1+(total>>p["b"])==rows["V_after"]>rows["V_before"],"checkpoint")
        rows.update(python_spot_rows=len(samples),floor_minimum_4096_ratio=4096*ratio//1)
        return 1-ratio/(1<<p["b"])

def hashes(graph,solution):
    data = {}
    for root,names in ((graph, ("states","rows","to","symbols","keys","receipt")),
                       (solution, ("weights","potential"))):
        for key in names:
            data[key] = digest(root/(key+".bin"))
    return data

def attestation(graph,solution,params,rows,claim,improved=None):
    info,x,t = ceilings(params,graph,solution)
    theta = challenge(graph,solution,params,rows)
    require(0<theta<1,"contraction")
    if improved is None:
        improved = claim
    require(improved<=Q(11,40),"low-gap event only proved up to 11/40")
    data = hashes(graph,solution)
    if params==json.loads((Path(__file__).parent/"h4.json").read_text()):
        require(data["receipt"]=="7d051f6745e4a6bf14788c577d918de6bb3c785ecf2114b83377e9330e4ee2b8",
                "historical graph digest")
        require(info["legacy_weights_sha256"]=="23c0b20a3cb73e98a076c8b9a164f0913bdbd7d3ef115df96bd766fc5925dad8",
                "historical monomial digest")
        require(data["potential"]=="a755fd3ff7e7bdf84821399647a67f1871afb968fbf999cf56130041e8f4f823",
                "historical vector digest")
    return dict(H=params["H"], parameters=params, sha256=data, weight_check=info, integer_check=rows,
                direct=certify(x,t,Q(1),claim),contraction=certify(x,t,theta,claim),
                short_paths_360th_power=short_alignment_bound(),
                longer_paths=certify(x,t,theta,improved,Q(91,90)))

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("graph","solution","parameters","integer_report"):
        parser.add_argument(name,type=Path)
    parser.add_argument("direct_target",type=Q)
    parser.add_argument("--longer-target",type=Q)
    args = parser.parse_args()
    print(json.dumps(attestation(args.graph,args.solution,json.loads(args.parameters.read_text()),
                                 json.loads(args.integer_report.read_text()),args.direct_target,
                                 args.longer_target),indent=2))
