"""Integer-only rate check using directed dyadic powers. No logarithm series."""
from fractions import Fraction as Q
from pathlib import Path
import argparse, json
HERE=Path(__file__).resolve().parent
BITS=192

def need(ok,why):
    if not ok:
        raise ArithmeticError(why)

def divide(value,den,upper):
    return (value+int(upper)*(den-1))//den

def reduce(m,e,upper):
    # Represents m*2^e. Always round on the chosen side.
    need(m>0,"nonpositive mantissa")
    b=max(0,m.bit_length()-BITS)
    v=divide(m,1<<b,upper)
    if v==1<<BITS:
        return v//2,e+b+1
    return v,e+b

def approx(q,upper):
    need(q>0,"nonpositive rational")
    p,d=q.numerator,q.denominator
    k=max(0,d.bit_length()-p.bit_length()+BITS+2)
    return reduce(divide(p<<k,d,upper),-k,upper)

def multiply(a,b,upper):
    return reduce(a[0]*b[0],a[1]+b[1],upper)

def power(q,n,upper):
    need(type(n) is int and n>=0,"integer exponent")
    total=(1,0)
    term=approx(q,upper)
    while n:
        if n&1:
            total=multiply(total,term,upper)
        term=multiply(term,term,upper)
        n//=2
    return total

def compare_one(pair):
    m,e=pair
    if m.bit_length()-1+e>0:return 1
    if m.bit_length()-1+e<0:return -1
    return int(m!=(1<<(m.bit_length()-1)))

def certificate(x,t,theta,length,a,upper):
    # a=P/Q, length=L/M. Compare x^(2QM) t^(PM) theta^(-LQ) with 1.
    p,q=a.numerator,a.denominator
    l,m=length.numerator,length.denominator
    factors=((x,2*q*m),(t,p*m),(1/theta,l*q))
    z=(1,0)
    for y,n in factors:
        z=multiply(z,power(y,n,upper),upper)
    return z

def check(p,entry):
    def rat(key):
        a=p[key]
        return Q(*a) if type(a) is list else Q(a,p["scale"])
    x,t=rat("x"),rat("t")
    theta,length=Q(entry["theta"]),Q(entry["path_length_factor"])
    lo,hi=(Q(z) for z in entry["rate"])
    a=Q(entry["target"])
    need(x>1>t>0 and 0<theta<=1 and lo<hi,"parameter ranges")
    args=(x,t,theta,length)
    low=certificate(*args,lo,False)
    high=certificate(*args,hi,True)
    target=certificate(*args,a,False)
    need(compare_one(low)>0 and compare_one(high)<0 and compare_one(target)>0,"threshold enclosure")
    return dict(target=str(a),lower_target=list(target),lower_left=list(low),upper_right=list(high))

def self_test():
    # Small powers with exact rational reconstruction cover the rounding path.
    count=0
    for y in (Q(1),Q(1,3),Q(7,5),Q(4097,4096),Q(1,2**257),Q(2**195-1,2**195)):
        for n in (0,1,2,3,7,63,201,1000):
            v=y**n
            for up in (False,True):
                m,e=power(y,n,up)
                r=m*Q(2)**e
                need((r>=v if up else r<=v) and compare_one((m,e))==((r>1)-(r<1)),"power control")
                count+=1
    return count

def run(paths):
    out={"bits":BITS,"exact_small_controls":self_test(),"certificates":{}}
    for path in paths:
        source=json.loads(path.read_bytes())
        if "certificate" in source:
            records=[source["certificate"]]
        elif "h4" in source:
            records=[source["h4"],source["h5"]]
        elif "weight_audit" in source:
            records=[dict(parameters=json.loads((HERE/"full66.json").read_bytes()),direct=source["rate"])]
        else:
            raise ValueError(path)
        for record in records:
            p=record["parameters"]
            key=path.stem+"-H"+str(p["H"])
            result={}
            for name in ("direct","contraction","longer_paths","canonical_longer_paths"):
                if name in record:
                    result[name]=check(p,record[name])
            out["certificates"][key]=result
    return out

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports",type=Path,nargs="+")
    print(json.dumps(run(parser.parse_args().reports),indent=2))
