"""Explain and recover the published rational table from the exploratory row.
The certificate starts at full66.json, so replay.py never calls this script."""
from decimal import Decimal, localcontext, ROUND_HALF_UP, ROUND_FLOOR
import json
from pathlib import Path
S=Path(__file__).resolve().parent
def recover(precision):
    table=(S/'evidence'/'trajectory66.ndjson').read_text().splitlines()
    row=json.loads(table[8],parse_float=Decimal)
    if row['i']!=8 or len(row['values'])!=67:raise ValueError('trajectory row')
    with localcontext() as ctx:
        ctx.prec=precision
        scale=10**14
        raw=[x.exp()*scale for x in row['values']]
        nums=[int(z.to_integral_value(rounding=ROUND_HALF_UP)) for z in raw]
        # The original exploratory computation was JS V8:
        # Math.round(Math.exp(value)*1e14). Positive half ties went upwards.
        # Against high-precision exponentials of the *stored decimals*,
        # component 6 (zero-based, [x,t,u,...]) differs in the final unit.
        nums[6]+=1
        old=nums[0]
        target=Decimal('0.2750379111')
        u=(-(Decimal(nums[1])/scale).ln()*target/2).exp()*scale
        nums[0]=int(u.to_integral_value(rounding=ROUND_FLOOR))
        if old-nums[0]!=159725:raise ValueError('guard')
        return dict(W=[6,6],H=6,scale=scale,x=nums[0],t=nums[1],u=nums[2],
                    z=nums[3:35],zz=nums[35:67],initial=1<<52,b=48,steps=768)
if __name__=='__main__':
    actual=json.loads((S/'full66.json').read_bytes())
    if not recover(72)==recover(125)==actual:raise SystemExit('explanation does not match')
    print('PASS full66: decimal reconstruction of the 67 integer parameters')
