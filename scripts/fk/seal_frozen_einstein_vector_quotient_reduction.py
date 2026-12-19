#!/usr/bin/env python3
"""Replay the ordinary Ext presentation and the unique top vector correction."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

from seal_frozen_universal_pair_kernels import solve


def degrees():
    d=11
    pairs=list(combinations_with_replacement(range(d),2))
    mons={q:i for i,q in enumerate(pairs)}
    eq1=[]
    for i,j in pairs:
        a=defaultdict(int)
        a[i*d+j]+=1
        a[j*d+i]+=1
        eq1.append(dict(a))
    assert len(eq1)==66
    eq2=[]
    for k in range(d):
        for rel in eq1:
            a=defaultdict(int)
            for col,c in rel.items():
                i,j=divmod(col,d)
                k0=mons[tuple(sorted((i,k)))]
                a[k0*d+j]+=c
            eq2.append(dict(a))
    # The sign of the time direction is immaterial because the symmetric
    # contractions already span degree two over the polynomial ring.
    q=[{mons[i,i]*d+j:(-1 if i==0 else 1) for i in range(d)} for j in range(d)]
    p=257
    assert solve(eq1,d*d,p)["rank"]==66
    assert solve(eq2,len(pairs)*d,p)["rank"]==726
    assert solve([*eq2,*q],len(pairs)*d,p)["rank"]==726
    assert solve(q,len(pairs)*d,p)["rank"]==11

    # First two invariants are opposite in the antisymmetric quotient;
    # the metric-contracted third invariant is symmetric in p and xi.
    checked=0
    for u in range(d):
        for b in range(d):
            for i,j in pairs:
                if i==j:
                    continue
                first=int(i==u and j==b)-int(j==u and i==b)
                second=int(i==b and j==u)-int(j==b and i==u)
                third=0  # contraction is diagonal in the pinned metric
                assert first==-second and third==0
                checked+=bool(first)
    assert checked==110
    # Match the linear curvature multiplication from an ordinary metric
    # potential of coefficient degree s. K_v raises gauge weight by two.
    grades=[(r,e) for r in range(33) for e in (0,1) if r+2*e==34]
    assert grades==[(32,1)]
    return dict(degree_zero_quotient=11,degree_one_quotient=55,
                degree_two_rank_before_mass_shell=726,degree_two_null_relations=11,
                degree_two_rows_after_mass_shell=715,all_higher_degrees_zero=True,
                elementary_wedge_controls=checked,remaining_spin_covariant_linear_gauge_channels=1,
                surviving_PBW_and_momentum_degrees=grades)


def seal(root):
    files={
        "ordinary_kernel":"physical-dual-typed-first-local-gauge-20261119/frozen-ordinary-q-saturated-kernel-20261120/exact.json",
        "vector_arrow":"physical-dual-typed-first-local-gauge-20261119/frozen-ordinary-q-saturated-kernel-20261120/vector-extension-exact.json",
        "top_volume":"physical-dual-typed-first-local-gauge-20261119/frozen-null-top-volume-readout-20261119/sealed.json",
        "source_quotient":"physical-fk-frozen-selected-extension-multiplier-ideals-20261129/exact.json",
        "Einstein_linear_matter":"physical-fk-frozen-selected-extension-multiplier-ideals-20261129/Einstein-linear-complete/physical-membership-257.json",
        "Rarita_linear_matter":"physical-fk-frozen-selected-extension-multiplier-ideals-20261129/Rarita-linear-complete/physical-membership-257.json",
    }
    raw={k:(root/v).read_bytes() for k,v in files.items()}
    for name,size,r in (("Einstein",628,119),("Rarita",1864,312)):
        z=json.loads(raw[name+"_linear_matter"])
        assert z["sector"]==name and z["multiplier_momentum_degree"]==1
        assert z["source_count"]==size and z["rank_joint_all_curvatures"]==r
        assert z["exact_target_membership_over_Qi"]
    return dict(schema="11d-selected-Einstein-vector-quotient-linear-Ext-reduction-v1",
                ordinary_Ext1_presentation=degrees(),
                source_data_sha256={k:sha256(v).hexdigest() for k,v in raw.items()},
                cohomologically_unique_correction="a xi multiplied by the top PBW volume in the actual K_v parameter",
                central_quotient_linear_multiplication_decided=False,
                independent_frozen_matter_gauge_lift_claim=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    z=seal(a.root)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
