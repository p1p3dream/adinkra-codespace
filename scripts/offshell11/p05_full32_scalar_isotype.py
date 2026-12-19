"""Isolate the entire 120 isotype of the scalar Clifford multiplicity by its Casimir."""
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from hashlib import sha256

def run():
    f=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05/p05_full32_rest_character-20261202.json"
    raw=f.read_bytes();d=json.loads(raw);rho=(8,6,4,2,0)
    def cas(h):return sum(F(x*(x+2*y),4) for x,y in zip(h,rho))
    records=[(par,h,m,dim,cas(h)) for par,ds in enumerate(d['full_decomposition']) for h,m,dim in ds]
    hit=[r[:4] for r in records if r[4]==21]
    assert hit==[(0,[2,2,2,0,0],2,120)]
    eig=sorted({r[4] for r in records});p=[F(1)]
    for v in eig:
        if v==21:continue
        q=[F(0)]*(len(p)+1)
        for i,c in enumerate(p):q[i]-=v*c/(21-v);q[i+1]+=c/(21-v)
        p=q
    assert all(sum(c*v**i for i,c in enumerate(p))==int(v==21) for v in eig)
    # Admissible signed rest inventories that actually occur in a SINGLE real scalar,
    # dimension <=152. Chiral spinor multiplicities must occur in real pairs.
    t={tuple(r['weight']):r for r in d['irreducible_twists_through_400']}
    types=[(tuple(h),m,n) for par,h,m,n,e in records if n<=152]
    assert sorted((n,m) for _,m,n in types)==[(1,2),(16,1),(16,1),(120,2)]
    rows=[]
    for signs in product(*[[(a,b) for a in range(m+1) for b in range(m+1-a)] for _,m,n in types]):
        ch=[sg for (h,m,n),sg in zip(types,signs) if n==16]
        if ch[0]!=ch[1]:continue
        dim=sum(n*sum(sg) for (h,m,n),sg in zip(types,signs))
        if not 0<dim<=152:continue
        sets=[[any(sg[side] and t[h]['multiplicities'][k] for (h,m,n),sg in zip(types,signs)) for k in range(7)] for side in range(2)]
        a,b=sets
        if all(a[i] for i in [1,2,4,6]) and all(b[i] for i in [0,3,5]) and (b[1] or b[4] or b[6]):
            rows.append([dim,[[n,list(h),list(sg)] for (h,m,n),sg in zip(types,signs) if sum(sg)]])
    assert len(rows)==1 and rows[0][0]==152
    return dict(character_sha=sha256(raw).hexdigest(),unique_casimir_21=hit,
        casimir_spectrum=list(map(str,eig)),projector_polynomial_low_to_high=list(map(str,p)),
        parity_dimensions=[32768*240]*2,min_signed_real_single_scalar_inventory_through152=rows,
        scope="Generic timelike scalar, no claim of a regular null projector, physical waves or kinetic.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
