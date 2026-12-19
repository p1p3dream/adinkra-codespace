"""Rest-frame signed inventory and pure Clifford kernel tests, no field fit."""
from itertools import combinations
from math import comb
from pathlib import Path
import json
from hashlib import sha256

P=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
def load(k):
    f=(P/("p05_full32_rest_"+k+"-20261202.json")).read_bytes()
    return json.loads(f),sha256(f).hexdigest()
def calc():
    C,h=load("character");R,h2=load("reverse"); rows=C["irreducible_twists_through_400"]
    assert R["ordinary_rest_pairing_weights"]=={'embedded_spinor_trace':'-9','gamma_traceless_vector_spinor':'1','metric_trace':'-9/4','metric_traceless':'1/4','three_form':'1/2'}
    assert {c["coefficient"] for c in load("forward")[0]["channels"] if c['source']=='traceless_metric'}=={'-1/2'}
    # Weights are doubled. Highest spatial vector n has weight 2 e1.
    # Gamma(n) annihilates exactly the 16 charge weights +1 along axis 1.
    from itertools import product
    S=[w for w in product((-1,1),repeat=5) if w.count(-1)%2==0]
    filled=[w for w in S if w[0]==1]
    empty=[w for w in S if w[0]==-1]
    assert len(filled)==len(empty)==8
    allw=[tuple(sum(w[i] for w in filled) for i in range(5))]
    assert allw==[(8,0,0,0,0)]
    # A monomial killed by the eight creators and the eight contractions is unique.
    assert sum(1 for mask in range(1<<16) if all(bool(mask & (1<<i))==(w[0]==1) for i,w in enumerate(S)))==1
    req=tuple(a-b for a,b in zip((4,0,0,0,0),allw[0]))
    assert req==(-4,0,0,0,0)
    bydim={}
    for r in rows:
        if r["dim"]<=65:bydim.setdefault(r["dim"],[]).append(r)
    dims=sorted(bydim); assert dims==[1,10,16,45,54]
    # For existence-only inventory and sign supports, duplicates never add types.
    # The conjugate 16s have identical type supports.
    types=[(d,tuple(bool(i) for i in bydim[d][0]['multiplicities'])) for d in dims]
    for d,mask in types:
        assert all(tuple(bool(i) for i in r['multiplicities'])==mask for r in bydim[d])
    choices=[]
    for j in range(1,len(types)+1):
        for subset in combinations(types,j):
            deg=sum(d for d,m in subset)
            if deg<=65:choices.append((deg,[d for d,m in subset],[any(m[i] for _,m in subset) for i in range(7)]))
    relax=[];mixed=[]
    for di,pi,p in choices:
        for dj,mi,m in choices:
            if di+dj>65:continue
            if not(all(p[i] for i in [1,2,4,6]) and all(m[i] for i in [0,3,5])):continue
            row=(di+dj,pi,mi)
            relax.append(row)
            if m[1] or m[4] or m[6]:mixed.append(row)
    assert min(relax)==(55,[54],[1])
    assert min(mixed)==(65,[54],[1,10])
    return dict(character_sha=h,reverse_sha=h2,annihilating_charge_count=16,
                unique_kernel_fock_degree=len(filled),doubled_kernel_weight=allw[0],
                needed_highest_weight_doubled=req,minimum_signed_inventory=min(relax),
                minimum_surviving_metric_sign_support_through_65=min(mixed),
                scope="Constant real Timelike isometric sections and adjoint readouts in signed definite valises. Necessary only; no existence for the 65 assignment.")
if __name__=='__main__':print(json.dumps(calc(),indent=2))
