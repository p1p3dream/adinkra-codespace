#!/usr/bin/env python3
"""Seal the B8 scalar chart results and the exact characteristic-zero bounds."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
import hashlib
import json

import numpy as np
import p05_full32_nonminimal_metric_filtration_characters as W


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(rows, p):
    a = [[int(x) % p for x in row] for row in rows]
    d = 1
    for j in range(len(a)):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[j], a[i] = a[i], a[j]
            d = -d
        c = a[j][j]
        d = d*c % p
        for i in range(j+1, len(a)):
            v = a[i][j]*pow(c,-1,p) % p
            a[i][j:] = [(x-v*y) % p for x,y in zip(a[i][j:],a[j][j:])]
    return d


def character_ranks():
    zero = (0,)*5
    one = Counter({zero:1})
    s = Counter(W.SIGNS)
    vw = [zero]+[tuple(z if i==j else 0 for i in range(5))
                 for j in range(5) for z in (-2,2)]
    v = Counter(vw)
    g2 = W.subtract(W.symmetric(W.SIGNS,2),v)
    g3 = W.subtract(W.symmetric(W.SIGNS,3),W.tensor(v,s))
    rr = W.symmetric(W.SIGNS,4)
    rr.subtract(W.tensor(v,W.symmetric(W.SIGNS,2)))
    rr.update(v)
    rr.update(tuple(x+y for x,y in zip(a,b)) for a,b in combinations(vw,2))
    assert all(x>=0 for x in rr.values()) and sum(rr.values())==46618
    d11 = W.boundary_width(11,("scalar",),g3,s)["scalar"]
    d12 = [W.mult(W.mul(W.exterior(W.SIGNS,12-j),g,j),zero)
           for j,g in enumerate((one,s,g2,g3,+rr))]
    assert d11==8 and d12==[1,1,0,2,4]
    return d11, d12


def main():
    p = ArgumentParser(description=__doc__)
    for key in ("pilot","scalar","invisible"):
        p.add_argument(key,type=Path)
    args=p.parse_args()
    root=Path(__file__).resolve().parents[2]
    doc=root/"docs/11d-offshell-work/P05"
    mod=read(args.scalar)
    inv=read(args.invisible)
    pilot=read(args.pilot)
    assert mod["bound_pilot_sha256"]==digest(args.pilot)
    for k in ("prime","sqrt_minus_one","bound_chart_sha256","common_inventory",
              "matched_multiplicity_sum","zero_top_from_nonextremal_matches"):
        assert inv[k]==mod[k]==pilot[k]
    p=mod["prime"]
    assert p==65521 and mod["sqrt_minus_one"]**2%p==p-1
    fam_path=doc/"p05_full32_metric_b8_fierz_family-20261203.json"
    ch_path=doc/"p05_full32_nonminimal_metric_filtration_characters-20261203.json"
    res_path=root/"docs/adynkra-11d-source-pairing-degree-gate-20260913.md"
    chart=doc/"p05_full32_metric_top_chart-20261203.json"
    assert mod["bound_fierz_family_sha256"]==digest(fam_path)
    assert mod["bound_chart_sha256"]==digest(chart)
    fam=read(fam_path)
    assert mod["corrected_r"]==fam["corrected_r"] and not any(mod["corrected_r"][:7])
    assert len(read(chart)["chart_rows"])==42
    c=np.array([y for b in mod["scalar_top_blocks"] for y in b["columns"]],dtype=np.int64).T
    assert c.shape==(42,10)
    cf=np.column_stack((c,np.asarray(fam["chart_M"],dtype=np.int64)))
    k=np.asarray(mod["scalar_plus_family_mod_joint_kernel"],dtype=np.int64)
    ck=cf@k % p
    assert not ck[:7].any()
    r=np.array(mod["corrected_r"],dtype=np.int64)
    checks=(
        ("complete_scalar_top_minor",c,7),
        ("complete_scalar_J_minor",c[:7],2),
        ("scalar_plus_trace_family_mod_minor",cf[:,:13],7),
        ("scalar_plus_family_mod_minor",cf,9),
        ("scalar_plus_family_J_mod_minor",cf[:7],4),
        ("scalar_plus_family_augmented_mod_minor",np.column_stack((cf,r)),10),
        ("scalar_plus_family_diagonal_preserving_mod_minor",ck,5),
        ("scalar_plus_family_diagonal_preserving_mod_augmented_minor",np.column_stack((ck,r)),6),
    )
    for key,a,w in checks:
        m=mod[key]
        assert len(m["rows"])==len(m["cols"])==m["rank"]==w
        assert determinant(a[np.ix_(m["rows"],m["cols"])],p)==m["determinant"]!=0
    d11,d12=character_ranks()
    assert read(ch_path)["q0_B8_allowed_image_widths"]["scalar"]==d11
    nonzero=[(test["weight"],x["witness"])
             for test in inv["invisible_q0_tests"] if test["weight"][0]<2
             for x in test["stats"]["exhaustive_component_contraction_witness"] if x["nonzero_q0"]]
    assert nonzero and all(w["literal_q0_value"]%p for _,w in nonzero)
    s_upper=d11-1
    sj_upper=sum((-1)**j*d12[j] for j in range(5))
    assert s_upper==7 and sj_upper==2
    archive=dict(
        schema="p05-metric-B8-scalar-sealed-v1",
        replay_input_sha256={key:digest(getattr(args,key)) for key in ("pilot","scalar","invisible")},
        input_sha256={f.name:digest(f) for f in (fam_path,chart,ch_path,res_path,
                            Path(__file__),Path(__file__).with_name("p05_full32_metric_b8_scalar_block.py"),
                            Path(__file__).with_name("p05_full32_metric_top_chart.cpp"))},
        finite_family_matrix=fam["chart_M"],exact_bounds=dict(
            global_scalar_q0_rank=d11,
            invisible_global_q0_witnesses=nonzero,
            scalar_top_rank=s_upper,
            diagonal_Koszul_tail_multiplicities_d0_to_d4=d12,
            scalar_diagonal_rank=sj_upper,
            new_fierz_directions_upper_bound=2,
            scalar_plus_family_top_rank=s_upper+2,
            scalar_plus_family_diagonal_rank=sj_upper+2,
            scalar_plus_family_diagonal_preserving_rank=s_upper-sj_upper,
            corrected_residual_in_scalar_plus_family=False),
        pilot=pilot, modular_top=mod, invisible=inv)
    print(json.dumps(archive,indent=2))


if __name__=="__main__":
    main()
