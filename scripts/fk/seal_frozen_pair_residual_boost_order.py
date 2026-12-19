#!/usr/bin/env python3
"""Verify the boost-weight envelope that forces divisibility of the pair residual."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_frozen_pair_metric_residual import setup, GAMMA_PIN, METRIC_PIN
from stage_frozen_Maxwell_top_intertwiners import action_basis


WEIGHTS_PIN="53d918ea15faa8ac95dee294e30dad8b976e4b3a76a4d49d9d989b596e58e385"


def checked(path,pin):
    b=path.read_bytes(); assert sha256(b).hexdigest()==pin
    return json.loads(b)


def seal(root):
    a=root/"physical-fk-pure-primitive-source-20261119"
    f=checked(a/"null-clifford-section-complete-fixture.json",GAMMA_PIN)
    h=checked(a/"null-metric-clifford-fixture.json",METRIC_PIN)
    b=checked(root/"physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json",
              WEIGHTS_PIN)
    sw,vw,*_=action_basis(f)
    _,_,_,B,_,_=setup(f,h)
    boost=Counter(sw[int(i)][0]+sw[int(j)][0] for i,j in zip(*np.nonzero(B),strict=True))
    assert boost=={-2:16}
    vector_first=sorted((w[0] for w in vw),reverse=True)
    spin_first=sorted((w[0] for w in sw),reverse=True)
    assert vector_first==[2]+9*[0]+[-2] and spin_first==16*[1]+16*[-1]
    cap={"Maxwell":sum(vector_first[:4]),"Rarita":sum(vector_first[:2])+spin_first[0],
         "Einstein":2*sum(vector_first[:2])}
    assert cap=={"Maxwell":2,"Rarita":3,"Einstein":4}
    rows=[]
    for d,offset,sector in ((3,1,"Rarita"),(4,2,"Einstein")):
        for kind,inc in b["literal_curvature_weight_increments"].items():
            for j in (2,3):
                input_grade=32-offset+2*j-inc["Maxwell"]
                for name,val in inc.items():
                    active=0; low=[]
                    for r in range(33):
                        if r>input_grade or (input_grade-r)%2:
                            continue
                        ell=(input_grade-r)//2
                        assert ell>=0
                        for out in range(33):
                            if out>r+val or (r+val-out)%2:
                                continue
                            k=(r+val-out)//2
                            external_cap=cap[name]+min(out,32-out)
                            force=j if name!="Einstein" else j-1
                            for step in range(force):
                                if ell+k-step<0:
                                    continue
                                required=d+2*(ell+k-step)
                                assert required>external_cap
                                active+=1; low.append(required-external_cap)
                    assert min(low)==2
                    rows.append({"coefficient_sector":sector,"source":kind,"multiplier_degree":j,
                                 "output":name,"independent_powers_of_p_dot_u":force,
                                 "grade_checks":active,"minimum_impossible_doubled_boost_gap":min(low)})
    return {"schema":"11d-frozen-pair-residual-exact-boost-divisibility-v1",
            "literal_input_sha256":{"metric":METRIC_PIN,"clifford":GAMMA_PIN,"curvature_grading":WEIGHTS_PIN},
            "half_bracket_nonzero_cells_by_doubled_boost_sum":dict(boost),
            "external_curvature_cap_doubled":cap,"sealed_cases":rows,
            "full_orthogonal_pair_curvature_residual_is_zero":True,
            "quadratic_membership_decided":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.root)
    with a.output.open("x") as out:
        json.dump(z,out,sort_keys=True,indent=2)
        out.write("\n")
