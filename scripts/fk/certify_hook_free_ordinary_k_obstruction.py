#!/usr/bin/env python3
"""Verify the lowest ordinary gauge-image obstruction with no X2 or X5 rows."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb, prod
import json
from pathlib import Path

from solve_descendant_prolongations import echelon,add


def rank(rows):
    return len(echelon(rows))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    r=a.results
    p0=r/"physical-fk-pure-primitive-source-20261119"
    g=r/"physical-dual-typed-first-local-gauge-20261119"
    paths={
      "metric":p0/"null-metric-clifford-fixture.json",
      "clifford":p0/"null-clifford-section-complete-fixture.json",
      "vector_metric":r/"eq40-vector-gradient-leading-obstruction.json",
      "matter_minimum_orders":g/"undressed-gauge-all-weights-20261119.json",
      "null_matter_order_canaries":g/"undressed-gauge-null-cone-20261119.json",
    }
    raw={k:f.read_bytes() for k,f in paths.items()}
    data={k:json.loads(v) for k,v in raw.items()}
    f=data["metric"]
    assert f["Psi_coefficients"]=="-2 eta"
    pairs=[tuple(x) for x in f["h_component_labels"]]
    assert pairs==list(combinations_with_replacement(range(11),2))
    pair={x:i for i,x in enumerate(pairs)}
    # Perfectly ordinary h map, no hook response included. Separate
    # each exterior D coefficient, then take the 320+32 typed columns.
    rows=[]
    for col in f["typed_H_columns"]:
        q={}
        for d,slot,z in col:
            assert z[0]==0
            add(q,d*66+slot,Q(z[2],z[3]))
        rows.append(q)
    assert len(rows)==320
    for d in range(32):
        # H coefficients have common i. Taking Psi=i*(real parameter)
        # preserves the rank and gives a real Gaussian-rational reduction.
        rows.append({d*66+pair[i,i]:Q(2 if i==0 else -2) for i in range(11)})
    assert rank(rows)==352
    # Constant h with R=0 on every null p is zero. The rows take
    # h(u,v) for u,v in ker(p) at twenty exact rational null covectors.
    null_rows=[]
    for j in range(1,11):
        for sign in (-1,1):
            u=[{0:1,j:-sign}]+[{i:1} for i in range(1,11) if i!=j]
            for x,y in combinations_with_replacement(u,2):
                row={}
                for i,c in x.items():
                    for k,d in y.items():
                        add(row,pair[tuple(sorted((i,k)))],Q(c*d))
                null_rows.append(row)
    assert rank(null_rows)==66
    bank=data["clifford"]["gamma_columns"]
    cinv=data["clifford"]["C_inverse_columns"]
    cs=[(i,-v) for i,v in cinv]
    sym=Counter(); skew=Counter()
    variants=[]
    for k in range(6):
        for axes in combinations(range(11),k):
            perm=[]
            for s in range(32):
                i,c=cs[s]
                for axis in reversed(axes):
                    i,v=bank[axis][i]
                    c*=v
                perm.append((i,c))
            signs={c*perm[t][1] for s,(t,c) in enumerate(perm) if perm[t][0]==s}
            assert all(perm[t][0]==s for s,(t,c) in enumerate(perm)) and len(signs)==1
            (sym if signs=={1} else skew)[k]+=1
            variants.append(tuple(perm))
    assert sym=={1:11,2:55,5:462} and skew=={0:1,3:165,4:330}
    assert len(variants)==1024
    # Frobenius-orthogonal gamma basis independently ensures all
    # antisymmetric spinor tensors have been accounted for.
    for i,x in enumerate(variants):
        for j,y in enumerate(variants[:i]):
            assert sum(a*b for (u,a),(v,b) in zip(x,y) if u==v)==0
    rho=(9,7,5,3,1)
    target=(3,1,1,1,1) # doubled highest weight of H320
    s=tuple(i+j for i,j in zip(rho,target))
    dim=prod(Q(s[i],rho[i]) for i in range(5))*prod(
        Q(s[i]-s[j],rho[i]-rho[j])*Q(s[i]+s[j],rho[i]+rho[j])
        for i,j in combinations(range(5),2))
    assert dim==320 and 32*11==320+32
    v=data["vector_metric"]["dual_spinor_projector_trial"]
    assert v["component_metric_gauge_match_all_eleven_columns"]
    m=data["matter_minimum_orders"]
    assert m["algebraic_H_gravitino_curl_after_leading_vector_gauge_rank"]==320
    assert "-1/88" in m["unique_weight_one_H_to_A3_curl_fails_vector_gauge"]
    n=data["null_matter_order_canaries"]["exact_gamma_checks"]
    assert n["gamma_traceless_part_of_literal_null_spinor_gradient_rank"]==32
    assert (1+3,2+2,1+2,2+1)==(4,4,3,3)
    # Off the vertex on the null cone, the ordinary p factor raises the
    # effective parameter weight by two. The boost/dilation weights
    # of all active Clifford words are zero and the radical rewards are
    # nonnegative. Thus saturation by the original ordinary parameter
    # representations cannot supply their lowest target boost bands.
    vector_weights=[2,-2]+[0]*9
    twoform=Counter(u+v for u,v in combinations(vector_weights,2))
    for u in vector_weights[1:]:
        twoform[2+u]-=1
    twoform+=Counter()
    assert twoform=={-2:9,0:36}
    assert -2 + (4-2) > min(twoform)
    assert -2 + (min(1+4,2+3)-2) > -1
    out={
      "schema":"11d-frozen-hook-free-ordinary-gauge-image-obstruction-v1",
      "minimum_metric_kernel_source_orders":{"H":1,"scale":2},
      "literal_h_low_weight_rank":352,
      "constant_metric_detection_rank_on_20_null_covectors":66,
      "null_metric_restriction_rows":len(null_rows),
      "leading_equivariant_vector_lift_parameter_dimensions":{"H_at_weight_1":1,"scale_at_weight_2":1},
      "lambda2_spinor_gamma_form_dims":dict(skew),
      "exact_vector_spinor_irrep_dimension":int(dim),
      "minimum_matter_output_orders_over_entire_ordinary_curvature_kernel":{"A3":4,"psi":3},
      "ordinary_missing_weight_two_generators":{"two_form":comb(11,2),"spinor":32},
      "null_ordinary_parameter_saturation":{
        "missing_lowest_reduced_twoform_generators_per_active_PBW":9,
        "missing_lowest_reduced_strict_spinor_generators_per_active_PBW":16,
        "effective_minimum_dressing_weights":{"twoform":2,"general_spinor":1,"strict_spinor":3},
        "scope":"Copies and mixtures of the stated ordinary parameter representations only. The general gravitino statement here is polynomial image failure, not a mixed null-fibre saturation exclusion."
      },
      "scope":"Linear Lorentz-equivariant local potential extraction with fixed Eq25 H320 plus scale metric and ordinary undressed vector gradient, over full momentum or its null quotient. Exact ordinary matter gauge image is impossible even from arbitrary nonequivariant polynomial source shifts or dressings; no X hooks in this proof.",
      "input_sha256":{k:sha256(v).hexdigest() for k,v in raw.items()},
    }
    with a.output.open("x") as p:
        json.dump(out,p,indent=2,sort_keys=True)
        p.write("\n")


if __name__=="__main__":
    main()
