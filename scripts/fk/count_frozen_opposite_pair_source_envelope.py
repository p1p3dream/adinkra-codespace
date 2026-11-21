#!/usr/bin/env python3
"""Count Spin(9) coefficient multiplicities before the normal extension gate."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from count_frozen_divided_pair_targets import ZERO, SPIN, VEC, ext, multiplicity, tensor
from stage_frozen_universal_orthogonal_pair import PIN


def run(data):
    spin=Counter(SPIN); vec=Counter(VEC)
    spinvec=tensor(spin,vec)
    assert sum(spinvec.values())==144
    # Before removing gamma trace, boosts +-1 contain a transverse
    # vector-spinor and a null-line spinor. The trace removes the latter
    # character, leaving a vector-spinor at each boost.
    H={-3:spin,-1:spinvec,1:spinvec,3:spin}
    assert sum(sum(x.values()) for x in H.values())==320
    E=[ext(SPIN,min(i,16-i)) for i in range(17)]

    @lru_cache(None)
    def support(sector,r,kind):
        mu=(4,0,0,0) if sector=="Einstein" else (3,1,1,1)
        boost=H if kind=="H" else {0:Counter({ZERO:1})}
        by=[]
        for h,rep in boost.items():
            k=(29 if kind=="H" else 30)-h
            assert k%2==0
            hi=k//2;lo=r-hi
            if not 0<=lo<=16:
                continue
            holes=16-hi
            assert holes in range(4)
            deg=multiplicity(E[lo],tensor(E[holes],rep),mu)
            by.append({"external_boost_doubled":h,"plus_holes":holes,"minus_exterior_degree":lo,
                       "Spin9_intertwining_multiplicity":deg})
        return by

    rows=[]
    for z in data["cases"]:
        name= z["sector"]
        j=z["multiplier_momentum_degree"]
        if j not in (2,3):
            continue
        kinds={}
        for kind in ("H","scale"):
            bands=[]
            for b in z["packets"][kind]["matter"]["bands"]:
                n=b["covariant_inputs"]
                if not n:
                    continue
                r=b["PBW_degree"]
                sub=support(name,r,kind)
                dim=sum(x["Spin9_intertwining_multiplicity"] for x in sub)
                assert dim>=n
                bands.append({"PBW_degree":r,"normal_power":j+1,"exact_polynomial_covariant_dimension":n,
                              "Spin9_intertwiners_before_polynomial_extension":dim,
                              "required_normal_gate_rank":dim-n,"boost_parts":sub})
            kinds[kind]=bands
        rows.append({"sector":name,"exponent":j,"carriers":kinds})
    return rows


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("covariants",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args()
    raw=a.covariants.read_bytes(); assert sha256(raw).hexdigest()==PIN
    rows=run(json.loads(raw))
    with a.output.open("x") as out:
        json.dump({"schema":"11d-frozen-opposite-pair-Spin9-source-envelope-v1",
                   "covariant_sha256":PIN,"packets":rows,"full_literal_source_rank_computed":False},
                  out,indent=2,sort_keys=True)
        out.write("\n")
