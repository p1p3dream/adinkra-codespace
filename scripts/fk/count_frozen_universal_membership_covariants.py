#!/usr/bin/env python3
"""Exact covariant source dimensions for the remaining frozen jet lift tests."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import comb
from pathlib import Path

from count_frozen_Maxwell_top_packet import RHO, SPIN, VECTOR, ZERO, exterior, plus, tensor
from count_frozen_physical_anchor_packets import WEYL, dimension, dominant, halfcounts, minus, orbit_regular
from seal_frozen_universal_membership_packets import DOUBLED


def sym(n):
    if n<0:
        return Counter()
    if n==0:
        return Counter({ZERO:1})
    return Counter(tuple(map(sum,zip(*slot,strict=True))) for slot in combinations_with_replacement(VECTOR,n))


def certify(layout):
    shell={j:sym(j)-sym(j-2) for j in sorted({row["multiplier_momentum_degree"] for row in layout})}
    assert all(sum(s.values())==dimension((2*j,0,0,0,0)) for j,s in shell.items())
    spin=Counter(SPIN)
    frame=tensor(Counter(VECTOR),spin)-spin
    assert sum(frame.values())==320
    small={(j,b):(tensor(c,frame) if b else c) for j,c in shell.items() for b in (False,True)}
    halves=halfcounts()

    @lru_cache(None)
    def ext(r,w):
        if w[0]>r or any((r-x)%2 for x in w):
            return 0
        a=(r-w[0])//2
        b=r-a
        left,right=halves[0][a],halves[1][b]
        if len(left)>len(right):
            left,right=right,left
        return sum(n*right.get(minus(w,v),0) for v,n in left.items())

    @lru_cache(None)
    def ext_irrep(r,w):
        top=plus(w,RHO)
        if w[0]>r or w[0]%2!=r%2:
            return 0
        # Combining orbit weights before calling the PBW counter cancels
        # most of the stabilizer repetition in the Weyl alternant.
        coeff=Counter()
        for d,s in WEYL:
            x=dominant(minus(top,d))
            if x[0]<=r:
                coeff[x]+=s
        n=sum(k*ext(r,x) for x,k in coeff.items() if k)
        assert n>=0
        return n

    @lru_cache(None)
    def product_irreps(mu,j,b):
        top=plus(mu,RHO)
        out=Counter()
        for beta,n in small[j,b].items():
            item=orbit_regular(plus(top,beta))
            if item is not None:
                w,s=item
                out[minus(w,RHO)]+=n*s
        assert all(n>=0 for n in out.values())
        clean=+out
        assert sum(n*dimension(w) for w,n in clean.items())==dimension(mu)*sum(small[j,b].values())
        return clean

    # Direct multiply-and-alternate controls, independent of the rearranged
    # product computation used for large PBW degrees.
    direct_checks=0
    for r in (0,1,2):
        for (j,b),char in small.items():
            full=tensor(exterior(SPIN,r),char)
            for mu in (*DOUBLED.values(),(2*j,0,0,0,0),(3,1,1,1,1)):
                top=plus(mu,RHO)
                check=sum(s*full[minus(top,d)] for d,s in WEYL)
                calc=sum(n*ext_irrep(r,w) for w,n in product_irreps(mu,j,b).items())
                assert check==calc
                direct_checks+=1

    out=[]
    for z in layout:
        s,j=z["sector"],z["multiplier_momentum_degree"]
        rep=DOUBLED[s]
        packets={}
        for kind,b in (("H",True),("scale",False)):
            packets[kind]={}
            for name,record in z["packets"][kind].items():
                bands=[]
                for row in record["bands"]:
                    r,ell=row["PBW_degree"],row["coefficient_degree"]
                    mu=(rep[0]+2*ell,*rep[1:])
                    assert row["coefficient_dimension"]==dimension(mu)
                    n=sum(k*ext_irrep(min(r,32-r),w) for w,k in product_irreps(mu,j,b).items())
                    bands.append({"PBW_degree":r,"coefficient_degree":ell,"covariant_inputs":n})
                packets[kind][name]={"covariant_inputs":sum(x["covariant_inputs"] for x in bands),"bands":bands}
        out.append({"sector":s,"multiplier_momentum_degree":j,"packets":packets})
    return {"schema":"11d-frozen-universal-membership-covariant-source-inventory-v1",
            "direct_character_cross_checks":direct_checks,"cases":out,
            "covariant_operator_rank_computed":False,"membership_decided":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("packet_inventory",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    blob=a.packet_inventory.read_bytes()
    source=json.loads(blob)
    assert source["schema"]=="11d-frozen-graded-universal-membership-packets-v1"
    result=certify(source["remaining_actual_membership_packets"]+source.get("known_free_lift_control_packets",[]))
    result["packet_inventory_sha256"]=sha256(blob).hexdigest()
    with a.output.open("x") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")
