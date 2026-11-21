#!/usr/bin/env python3
"""Seal exact generic strict ordinary scalar-gauge descent on all 77 fixed columns."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from math import gcd,lcm,prod
from pathlib import Path
import numpy as np

from audit_p0_capture_and_weyl_scalar import DT
from replay_ordinary_null_weyl_dependencies import P,sha


def obj(p):
    return json.loads(p.read_text())


def main():
    a=ArgumentParser(description=__doc__)
    for name in ("spacelike_g4","span","span_fixture","first","full","fields","source","source_weyl_seal",
                 "null_physical","out"):
        a.add_argument(name,type=Path)
    p=a.parse_args()
    g=obj(p.spacelike_g4)
    span=obj(p.span)
    fixture=obj(p.span_fixture)
    assert g["schema"]=="11d-ordinary-spacelike-G4-exact-one-remaining-line-v1"
    assert g["spacelike_compensated_G4_characteristic_zero_rank_on_two_direction_slice"]==1
    assert span["schema"]=="11d-spacelike-Rarita-covector-span-v1" and span["exact_rank"]==320
    assert span["fixture_sha256"]==sha(p.span_fixture) and fixture["Gamma1_maps_test_covector_to_opposite_B5_boost_block"]
    actual=p.first/"routes/probe-0.txt"
    cross=p.full/"routes/probe-0.txt"
    assert actual.read_bytes()==cross.read_bytes()
    rarm=obj(p.full/"routes/compiled.json")
    confirm=obj(p.full/"raw/compiled.json")
    assert confirm["chart_B5_p1"]==rarm["chart_B5_p1"]==1
    assert confirm["raw_metric_vector_tests"][0]=="e10" and confirm["spinor_weight_coordinate_tests"][0]==0
    assert confirm["strict_A3_plan_sha256"]==fixture["strict_A3_plan_sha256"]
    assert rarm["probes"][0]["sha256"]==sha(actual) and rarm["probes"][0]["combined_routes"]==43980
    assert rarm["H_only_manifest_sha256"]==sha(p.full/"raw/compiled.json")
    assert rarm["independent_scale_sha256"]==sha(p.full/"scale.json")
    s=obj(p.source_weyl_seal)
    assert s["ordinary_highest_Weyl_zero_in_characteristic_zero"]
    assert g["only_possible_global_ordinary_joint_line"]==[[x["column"],x["coefficient"],0] for x in s["verified_sources"]]
    L1=0
    for r in s["verified_sources"]:
        f=p.source/f"exact-source-column-{r['column']:02}.bin"
        assert g["sources_sha256"][str(r["column"])]==r["raw_sha256"]==sha(f)
        vals=np.memmap(f,dtype=DT,mode="r")
        assert len(vals)==r["terms"]
        for i in range(0,len(vals),1<<19):
            v=vals[i:i+(1<<19)]
            x=v["lo"].view("<i8")
            assert np.all(v["hi"]==np.where(x<0,np.uint64(2**64-1),np.uint64(0)))
            assert int(x.min())>-(1<<63)
            b=np.abs(x)
            L1+=abs(r["coefficient"])*(int(b.sum()) if int(b.max())*len(b)<1<<63 else sum(map(int,b)))
    terms=[];den=[]
    for line in actual.read_text().splitlines():
        d,*tail=map(int,line.split())
        roots=tail[:d]
        code,a,b,x,y=tail[d:]
        n=0
        while code:
            assert 1<=code&63<=32
            n+=1;code>>=6
        assert n in (0,2,4)
        den.extend((b,y))
        terms.append((abs(Fraction(a,b))+abs(Fraction(x,y)))*2**n*prod(17 if j==5 else 11 for j in roots))
    common=lcm(*den)
    bound=10*L1*sum(z*common for z in terms)
    assert gcd(4*common,prod(P))==1 and int(bound)==bound<prod(P)
    assert len(terms)==43980 and (p.fields/"finished_utc").is_file()
    hashes={}
    for q in P:
        k=p.first/"rows/residual.jsonl" if q==P[0] else p.fields/f"{q}/residual.jsonl"
        row=obj(k)
        assert row["prime"]==q and row["chart_B5_p1"]==1 and row["ordinal"]==0
        assert row["routes"]==len(terms) and not row["errors"] and not row["leading_residual"]
        hashes[q]=sha(k)
    null=obj(p.null_physical)
    assert null["joint_rank_exact"]==72 and null["entire_exact_kernel_physically_trivial"]
    result={"schema":"11d-frozen-ordinary-scalar-preserving-generic-exact-joint-kernel-v1",
            "rank_characteristic_zero":76,"kernel_dimension":1,
            "basis":[g["only_possible_global_ordinary_joint_line"]],
            "null_physical_curvature_image":[0,0,0],
            "replayed_Rarita_covector_span":320,"Rarita_exact_field_receipts":hashes,
            "Rarita_numerator_bound":str(int(bound)),"Rarita_common_denominator":4*common,
            "Rarita_route_sha256":sha(actual),"Rarita_span_sha256":sha(p.span),
            "scale_completed_G4_receipt_sha256":sha(p.spacelike_g4),"null_Euler_sha256":sha(p.null_physical),
            "global_extension":[
                "On each nonzero fibre the globally zero Weyl tensor gives a unique gradient plus conformal decomposition.",
                "The gradient plus conformal injection has constant rank off the origin. Its inverse on its image is regular and glues. Normality then makes the scale polynomial coefficientwise in PBW.",
                "With that scale, G4 and Rarita vanish on the scalar-gauge image at the tested nonnull fibre. The tested four-form covector spans its irreducible stabilizer quotient. The Rarita span is independently rank 320.",
                "The complex nonnull orbit and homogeneous dilation give a dense set of momenta; polynomial identities extend to the full momentum ring."
            ],
            "scope":"The exact kernel of the fixed 77 constant-coefficient source family with scalar-preserving gauge laws and the specified strict ordinary curvature readouts. It neither realizes the full ordinary target gauge K nor supplies generic physical off-shell F."}
    with p.out.open("x") as s:json.dump(result,s,indent=2,sort_keys=True);s.write("\n")
    print("Exact generic ordinary fixed-family rank 76; the sole line has zero physical Euler curvature.")


if __name__=="__main__":
    main()
