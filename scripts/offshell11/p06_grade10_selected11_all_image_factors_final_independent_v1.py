#!/usr/bin/env python3
"""Independent final selected11 image-factor binder and exact source rank."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
PRODUCER=BASE/"actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
OUT=BASE/"actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-independent-v1.json"
COUNT={1:636,3:24484,5:186679,7:477743,9:477743,11:186679,13:24484}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def checked(path):
    item=json.loads(path.read_text())
    assert item["passed"],path
    for relative,expected in item.get("input_sha256",{}).items():
        assert digest(ROOT/relative)==expected,(path,relative)
    return item


def rank(rows):
    pivots={}
    for row in rows:
        vector={i:Fraction(value) for i,value in enumerate(row) if value}
        while vector:
            pivot=min(vector)
            previous=pivots.get(pivot)
            if previous is None:
                scale=vector[pivot]
                pivots[pivot]={i:value/scale for i,value in vector.items()}
                break
            factor=vector[pivot]
            for i,value in previous.items():
                updated=vector.get(i,0)-factor*value
                if updated:
                    vector[i]=updated
                else:
                    vector.pop(i,None)
    return len(pivots)


def dot(row,column):
    return sum((x*y for x,y in zip(row,column)),Fraction(0))


def main():
    assert not OUT.exists()
    final=checked(PRODUCER)
    assert final["schema"]=="p06-grade10-selected11-all-image-factors-final-binder-v1"
    source=checked(BASE/"actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json")
    h12_input0=checked(BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json")
    h12_input1=checked(BASE/"actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json")
    h14_rows=[checked(BASE/f"actual-image-curvature-fourform-grade10-h14-full17-row{src}-{dst}-dual-v1.json")
              for src,dst in ((0,296),(2452,5259))]
    first=checked(BASE/"actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json")
    two=checked(BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json")
    image=checked(BASE/"actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json")
    first_gate=checked(BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-independent-v1.json")
    audited_two=checked(BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-independent-v1.json")
    controls={h:checked(BASE/f"actual-image-curvature-fourform-grade10-h{h}-remaining-two-image-factors-controls-independent-v1.json")
              for h in (12,14)}
    paths=[PRODUCER,*[BASE/name for name in (
        "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json",
        "actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json",
        "actual-image-curvature-fourform-grade10-h14-full17-row0-296-dual-v1.json",
        "actual-image-curvature-fourform-grade10-h14-full17-row2452-5259-dual-v1.json",
        "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json",
        "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json",
        "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json",
        "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-independent-v1.json",
        "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-independent-v1.json",
        "actual-image-curvature-fourform-grade10-h12-remaining-two-image-factors-controls-independent-v1.json",
        "actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-controls-independent-v1.json")]]
    branches={}
    for sign in ("plus","minus"):
        basis=[[Fraction(x) for x in column] for column in source["branches"][sign]["remaining_full38_source_basis"]]
        assert len(basis)==11 and all(len(column)==38 for column in basis)
        raw_h12=[[Fraction(x) for x in row] for row in
                 h12_input0["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        assert len(raw_h12)==8
        raw_h12.append([Fraction(x) for x in h12_input1["branches"][sign]["projected_row_on_selected11"]])
        raw_h14=[[dot([Fraction(x) for x in item["full38_raw_target_row"]],column)
                  for column in basis] for item in h14_rows]
        raw=raw_h12+raw_h14
        assert len(raw)==11 and all(len(row)==11 for row in raw)
        first_weights=first["branches"][sign]["primitive_integer_target_weights"]
        assert len(first_weights)==9
        factors=[[sum(first_weights[i]*raw[i][j] for i in range(9)) for j in range(11)]]
        for item in two["branches"][sign]["remaining_image_factors"]:
            weights=item["primitive_integer_target_weights"]
            assert weights==item["h12_weights"]+item["h14_weights"] and len(weights)==11
            factors.append([sum(weights[i]*raw[i][j] for i in range(11)) for j in range(11)])
        assert rank(factors)==3
        fhat=[[Fraction(x) for x in row] for row in
              image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(fhat)==3 and rank(fhat+factors)==3
        asserted_kernel=[[Fraction(x) for x in column] for column in
                         final["branches"][sign]["source_kernel_basis"]]
        assert len(asserted_kernel)==8 and all(len(column)==11 for column in asserted_kernel)
        assert rank(asserted_kernel)==8
        assert all(dot(row,column)==0 for row in factors+fhat for column in asserted_kernel)
        assert first_gate["branches"][sign]["selected_source_dimension_after_necessary_row"]==10
        assert audited_two["branches"][sign]["joint_three_raw_fhat_factor_rank"]==3
        assert final["branches"][sign]["selected_source_dimension_after_all_three_factors"]==8
        assert final["branches"][sign]["nonnull_fhat_image_rank_after_all_three_factors"]==0
        expected_controls={(h,n) for h,degrees in ((12,(1,3,5,7,9,11)),(14,(1,3,5,7,9,11,13))) for n in degrees}
        actual_controls={}
        for h,receipt in controls.items():
            for item in receipt["controls"]:
                if item["branch"]!=sign:
                    continue
                assert all(any(int(x) for x in component) for component in item["exact_weighted_output"])
                assert item["exact_weighted_output"]==item["one_record_doubling_delta"]
                actual_controls[h,item["radical_degree"]]=item
        assert set(actual_controls)==expected_controls
        sectors={}
        for h,degrees in ((12,(1,3,5,7,9,11)),(14,(1,3,5,7,9,11,13))):
            sectors[str(h)]={}
            for n in degrees:
                stem=f"actual-image-curvature-fourform-grade10-h{h}-remaining-two-image-factors-n{n}-{sign}"
                producer_path=BASE/f"{stem}-rank-v1.json"
                independent_path=BASE/f"{stem}-independent-v1.json"
                p,a=checked(producer_path),checked(independent_path)
                assert p["branch"]==a["branch"]==sign and p["radical_degree"]==a["radical_degree"]==n
                weights=[entry["h12_weights" if h==12 else "h14_weights"] for entry in
                         two["branches"][sign]["remaining_image_factors"]]
                assert p["primitive_weights_for_two_remaining_factors"]==a["primitive_weights_reconstructed"]==weights
                assert p["full_pbw_reverse_by_input"]==a["full_pbw_reverse_by_input"]
                assert len(a["full_pbw_reverse_by_input"]["1" if h==12 else "2452"])==(7 if h==12 else 29)
                producer_rank=p.get("complete_ambient_response_rank_on_remaining_two_factors",
                                    p.get("complete_n1_ambient_response_rank_on_remaining_two_factors"))
                assert producer_rank==a["two_factor_response_rank"]==0
                assert a["complete_raw_target_weight_basis_zero"]
                assert a["complete_raw_target_weight_columns"]==COUNT[n]
                assert all(item["all_rows_zero"] for item in p["entries"]+a["entries"])
                assert [item["raw_target_weight_columns"] for item in p["entries"]]==[
                    item["raw_target_weight_columns"] for item in a["entries"]]
                assert final["branches"][sign]["complete_independent_ambient_sectors"][str(h)][str(n)]["independent_sha256"]==digest(independent_path)
                paths.extend((producer_path,independent_path))
                sectors[str(h)][str(n)]=COUNT[n]
        assert sum(sectors["12"].values())==1353964
        assert sum(sectors["14"].values())==1378448
        branches[sign]={"source_factor_rank":3,"source_kernel_dimension":8,
                        "fhat_rank_on_kernel":0,"ambient_sectors":sectors,
                        "complete_ambient_raw_columns_per_branch":2732412,
                        "complete_unrestricted_controls_per_branch":13}
    report={"schema":"p06-grade10-selected11-all-image-factors-final-independent-v1",
            "passed":True,"branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in paths},
            "scope":"Independent exact three-factor selected11 source rank and 8D kernel audit, together with every separate h12/h14 ambient correction functional on its complete raw type768 target-weight basis and unrestricted degree-wise mutations. The nonnull Fhat witness rank is zero on the necessary selected8 kernel in both sign branches. This excludes only the declared homogeneous grade10 strict regular-G4 common physical-84 source family at the tested nonnull momentum; it does not decide mixed grades or other parent classes."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
