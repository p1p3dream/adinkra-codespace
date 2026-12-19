#!/usr/bin/env python3
"""Bind the first grade-eight h1 selected necessary source equation."""

import hashlib
import json
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
NAMES = {
    "manifest":"actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json",
    "source_audit":"actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json",
    "c_rank":"actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json",
    "c_rank_audit":"actual-image-curvature-fourform-grade8-full47-remote-sparse-independent-v1.json",
    "jet":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-v1.json",
    "jet_audit":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-independent-v1.json",
    "target":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-v1.json",
    "target_audit":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-independent-v1.json",
    "n0_character":"actual-image-selector-n0-ambient-total768-independent-character.json",
    "n0_module":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json",
    "n0_raw":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.json",
    "n0_quotient":"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-input0-quotient-v2.json",
}
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def height(item):
    q,s,theta=item["q"],item["s_power"],item["theta"]
    d=32-theta
    valid=[]
    for n in range(17):
        if not 0<=d-n<=16:continue
        t=q-1+n-d//2
        if t%2:continue
        order=t//2
        if order>=s:valid.append((n+2*order,n,order))
    assert valid
    return min(valid)


def main():
    assert not OUT.exists()
    paths={k:P06/v for k,v in NAMES.items()}
    data={k:json.loads(p.read_text()) for k,p in paths.items()}
    assert all(v["passed"] for v in data.values())
    assert len(data["manifest"]["entries"]) == 47
    first=[(height(item),i) for i,item in enumerate(data["manifest"]["entries"])]
    assert sorted((h,i) for (h,_,_),i in first if h==1)==[(1,28)]
    assert min(h for (h,_,_),i in first if i!=28)==3
    assert data["jet"]["source_index"]==28 and data["jet"]["split_support"]==204
    assert data["jet_audit"]["passed"] and data["target_audit"]["passed"]
    target=data["target"]
    value=next(v for state,v in target["lowest_output_cells"]+target["largest_output_cells"] if state==36851)
    assert value==59241600 and target["full_output_denominator"]==64
    assert value//64==925650
    assert target["full_output_support"]==36
    assert data["n0_character"]["total_multiplicity"]==2
    assert data["n0_module"]["dimension_per_sector"]==768
    assert data["n0_module"]["target_weight"]==[-1,-1,-1,1]
    assert data["n0_module"]["target_weight_multiplicity_per_sector"]==12
    assert data["n0_raw"]["source_output_states"]==data["n0_quotient"]["source_output_states"]
    assert 36851 in data["n0_quotient"]["type768_clean_literal_outputs"]
    assert data["n0_quotient"]["ambient_type768_real_columns"]==48
    assert data["n0_quotient"]["ambient_exact_rank_on_36_complex_outputs"]==18
    assert data["n0_quotient"]["with_source_exact_rank"]==19
    branches={}
    e=[0]*47;e[28]=1
    for sign in ("plus","minus"):
        c=data["c_rank"]["branches"][sign]
        rows=[w["row"] for w in c["C_witnesses"]]
        assert c["C_exact_rank"]==3 and c["C_kernel_dimension"]==44
        assert len(rows)==3 and rank(rows,47)==3 and rank(rows+[e],47)==4
        assert data["c_rank_audit"]["branches"][sign]["C_exact_rank"]==3
        branches[sign]={"C_kernel_dimension":44,
                        "C_plus_h1_coordinate_rank":4,
                        "necessary_dimension_after_h1":43}
    report={
        "schema":"p06-grade8-q6-theta20-40010-h1-first-necessary-binder-v1",
        "passed":True,
        "category":"homogeneous grade8 strict regular-G4 common physical84 A-prime, normalized nonnull p=z test",
        "unique_generic_h1_source_index":28,
        "unique_generic_h1_label":"primitive q6 theta20 40010 copy1",
        "actual_split_N1_support":204,
        "literal_row":[0,36851],
        "source_row_value":925650,
        "complete_h0_N0_type768_abstract_dimension_per_sector":768,
        "complete_h0_N0_copies":2,
        "N0_relevant_weight_per_sector":12,
        "N0_literal_row_zero_on_all_relevant_weight_vectors":True,
        "branches":branches,
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths.values()},
        "scope":"One selected necessary h1 equation forces the unique first-height q6 coefficient to zero on the complete C-sigma constrained grade8 source, reducing 44 to 43 in both nonnull sign branches. This is a split-radical selector test at nonnull p=z, not a claim that p is null. Later heights, complete selector compatibility, mixed grades, other parents and off-shell closure remain open. Independent audit of the type768 quotient is required before promotion.",
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":main()
