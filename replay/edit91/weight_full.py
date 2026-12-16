"""Exact transition weights from Kawane v1 or a specified rational parameter file."""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,struct,array,sys,json
def need(ok,why):
    if not ok:raise ValueError(why)
def digest(file):
    with open(file,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
DEFAULT=dict(W=5,H=4,x=1103671000,t=485346419,u=999458823,
             z=[1032502450,1018462723,1008905038,1002447522,
                1006552844,999021433,1002202779,999021332],
             scale=10**9,b=42,initial=2**50,steps=100)
def features(k,H,paired=False):
    # The leading bit is a delimiter, below it are the actual bits, newest last.
    window=((k>>8)&255,k&255)
    op=k>>16
    need(op in range(4) and ((op!=3)==bool(window[0])) and ((op!=2)==bool(window[1])),k)
    seq=[]
    for bits in window:
        if bits:need(1<=bits.bit_length()-1<=H+1,k)
        seq.append([(1 if not (bits&m).bit_count()%2 else -1)
                    if bits.bit_length()>m.bit_length() else 0
                    for m in range(3,2**(H+1),2) if m.bit_count()%2==0])
    if paired:return op,tuple(seq[0]+seq[1])
    return op,tuple(x+y for x,y in zip(*seq))
def compute(folder,out,p):
    need(sys.byteorder=='little' and p['W']==[6,6] and p['H']==6,'platform or shape')
    def number(v):
        return F(*v) if type(v)==list else F(v,p['scale'])
    x,t,u=map(number,(p['x'],p['t'],p['u']))
    zs=list(map(number,p['z']+p.get('zz',[])))
    need(x>1 and 0<t<1 and u>0 and all(z>0 for z in zs),'parameter range')
    b=p['b']
    need(1<=b<=50 and len(zs)==2**(p['H']-1)*(1+int('zz' in p)),'precision or supports')
    base=[(x/2)**2,t*(x/2)**2,x*t*u/2,x*t/(2*u)]
    lut=[{i:z**i for i in range(-2,3)} for z in zs]
    raw=(folder/'keys.bin').read_bytes()
    keys=[k for k, in struct.iter_unpack('<I',raw)]
    need(len(keys)==len(set(keys)) and keys,'duplicate keys')
    seen={}
    weights=[]
    receipt=hashlib.sha256()
    for key in keys:
        op,eff=features(key,p['H'],'zz' in p)
        sig=op
        for e in eff:sig=(3*sig+e+1) if 'zz' in p else (5*sig+e+2)
        if sig not in seen:
            a=base[op]*(1<<b)
            for row,e in zip(lut,eff):a*=row[e]
            w=-(-a.numerator//a.denominator)
            need(0<w<1<<b and w-1<a<=w,'rounding error')
            seen[sig]=w
            receipt.update(sig.to_bytes(16,'little')+struct.pack('<Q',w))
        weights.append(seen[sig])
    out.mkdir()
    (out/'weights.bin').write_bytes(array.array('Q',weights).tobytes())
    (out/'settings.txt').write_text('%d %d %d\n'%(b,p['initial'],p['steps']),'ascii')
    h=dict(keys_digest=digest(folder/'keys.bin'),symbols=len(keys),monomials=len(seen),
           monomial_digest=receipt.hexdigest(),parameters=p,
           weights_sha256=digest(out/'weights.bin'))
    (out/'weights.json').write_text(json.dumps(h,indent=2)+'\n','ascii')
    print(json.dumps(h))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('graph',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--settings',type=Path,required=True)
    a=ap.parse_args()
    compute(a.graph,a.out,json.loads(a.settings.read_bytes()) if a.settings else DEFAULT)
