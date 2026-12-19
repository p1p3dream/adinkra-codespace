#!/usr/bin/env python3
"""Count linear multiplier packets for each ordinary curvature sector."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from count_frozen_divided_pair_targets import ZERO, SPIN, VEC, ext, multiplicity, tensor
from count_frozen_universal_membership_covariants import certify
from seal_frozen_universal_membership_packets import DOUBLED, INPUTS, packet


def inventory(root, out):
    z, pin=INPUTS["weights"]
    raw=(root/z).read_bytes()
    assert sha256(raw).hexdigest()==pin
    increments=json.loads(raw)["literal_curvature_weight_increments"]
    sizes=certify([packet(s,1,increments) for s in DOUBLED])
    E=[ext(SPIN,min(j,16-j)) for j in range(17)]
    spin=Counter(SPIN)
    spinvec=tensor(spin,Counter(VEC))
    frame={-3:spin,-1:spinvec,1:spinvec,3:spin}
    @lru_cache(None)
    def multiplicity_at(s,r,j,k):
        mu=DOUBLED[s][1:]
        c=frame if k=="H" else {0:Counter({ZERO:1})}
        boost=(29 if k=="H" else 30)+(2 if j=="metric" else 0)-r
        m=0
        for h,char in c.items():
            assert (r+boost-h)%2==0
            a=(r+boost-h)//2
            b=r-a
            if 0<=a<=16 and 0<=b<=16:
                m+=multiplicity(E[b],tensor(E[16-a],char),mu)
        return m
    for x in sizes["cases"]:
        s=x["sector"]
        for k,modes in x["packets"].items():
            for j,d in modes.items():
                for b in d["bands"]:
                    r=b["PBW_degree"]
                    # Includes the cases where the entire local highest
                    # space fails to extend as a polynomial covariant.
                    local=multiplicity_at(s,r,j,k)
                    n=b["covariant_inputs"]
                    b["complementary_pair_Spin9_intertwining_dimension"]=local
                    b["required_null_rotation_square_rank"]=local-n
                    assert local>=n
    result={"schema":"11d-frozen-universal-linear-sector-inventory-v1",
            "literal_weight_receipt_sha256":pin,
            "direct_character_cross_checks":sizes["direct_character_cross_checks"],
            "cases":sizes["cases"],"polynomial_extension_gate_power":2,
            "literal_curvature_rank_computed":False,"per_sector_linear_membership_decided":False}
    with out.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print({x["sector"]:{k:{j:m["covariant_inputs"] for j,m in v.items()}
                         for k,v in x["packets"].items()} for x in result["cases"]},flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    inventory(a.root,a.output)
