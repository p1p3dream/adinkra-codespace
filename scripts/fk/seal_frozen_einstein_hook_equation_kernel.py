#!/usr/bin/env python3
"""Bind the graviton line, its radical bound and the physical-selector check."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from solve_descendant_prolongations import echelon
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_graviton_hook import metric_head
from verify_frozen_null_next_frame_fock import BUCKETS
from verify_frozen_physical_A3_socle_head import physical_fields


def compare_basis(H,den,labels,basis):
    assert basis["frame_labels"]==[list(q) for q in labels]
    modes=[(key,vec) for key,p in basis["sectors"].items() for vec in p]
    assert len(modes)==1
    key,mode=modes[0]
    sector,parity=map(int,key.split(":"))
    tags=basis["frame_tags"]
    comp={}
    for e,num,dd in mode["entries"]:
        j,k=divmod(e,16)
        tag=tags[j]
        f=int(BUCKETS[sector^((tag>>1)&7),parity][k])
        z=Q(num,dd)
        comp[j,f]=(z,0) if tag%2==0 else (0,z)
    c,k=divmod(mode["unit_free_column"],16)
    s=tags[c]
    f=int(BUCKETS[sector^((s>>1)&7),parity][k])
    a,b=(Q(int(z),den) for z in H[c,f])
    ratio=(a,b) if s%2==0 else (b,-a)
    assert any(ratio)
    for j in range(len(labels)):
        for m in range(256):
            assert mul(ratio,comp.get((j,m),(0,0)))==tuple(Q(int(z),den) for z in H[j,m])
    return {"exact_field_cells":len(labels)*256,"basis_support":len(comp),
            "normalized_head_to_unit_Fock_basis_ratio_Qi":[str(z) for z in ratio]}


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("results",type=Path)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    root=a.results
    g=root/"physical-dual-typed-first-local-gauge-20261119"
    p=root/"physical-fk-pure-primitive-source-20261119"
    f,d,_,_,_,L,_,H,_,den=metric_head(root)
    x=g/"frozen-physical-metric-transverse-hook-rank-20261119"
    files={"head_replay":g/"frozen-null-normalized-graviton-hooks-20261119.json",
           "Fock_minors":x.with_suffix(".verified.json"),
           "independent_Fock_basis":x.with_suffix(".basis.json"),
           "radical_obstruction":g/"frozen-null-normalized-graviton-radical-20261119.json",
           "strict_metric_zero_A3":p/"reduced-null-physical-typed-H-induced-A3-v3.json",
           "metric_selector":p/"reduced-null-euler-metric-selector-gate-v2.json",
           "strict_full_lift":g/"frozen-full-null-physical-lift-typed-20261119.json",
           "vector_saturation":f["vector_saturation"]}
    z={k:json.loads(v.read_bytes()) for k,v in files.items()}
    rep=z["Fock_minors"]
    assert rep["head_mode"]=="transverse_tracefree_metric_plus_both_hooks"
    assert rep["exact_kernel_dimension"]==1 and len(rep["blocks"])==16
    assert sorted(b["rank"] for b in rep["blocks"])==[2303]+[2304]*15
    assert all(b["independent_dephased_minor"] for b in rep["blocks"])
    assert rep["basis_sha256"]==sha(files["independent_Fock_basis"])
    equality=compare_basis(H,den,L,z["independent_Fock_basis"])
    assert all(not b["nonzero_cells"] for b in z["head_replay"]["full_hooks_on_the_free_normalized_metric_lift"])
    rad=z["radical_obstruction"]
    assert rad["exact_obstruction_rank_lower_bound"]==16 and rad["minor_determinant_mod_65537"]
    assert rad["independent_uncollected_Gaussian_word_coefficients_replayed"]==256
    strict=z["strict_metric_zero_A3"]
    assert not strict["values"] and strict["independent_ordered_word_replay"]
    assert z["strict_full_lift"]["input_sha256"]["metric_top_zero_A3"]==sha(files["strict_metric_zero_A3"])
    assert strict["metric_fixture_sha256"]==sha(f["geometry"])
    h,_,_=physical_fields(f,d)
    pairs=sorted(set(q for s in h for q in s))
    assert all(2<=a<=b<=10 for a,b in pairs)
    for b in h:
        assert all(sum(b.get((i,i),(0,0))[k] for i in range(2,11))==0 for k in (0,1))
    real_rows=[]
    for b in h:
        y=[b.get(p,(0,0)) for p in pairs]
        r,i=zip(*y)
        for x in (r+tuple(-q for q in i),i+r):
            real_rows.append({j:v for j,v in enumerate(x) if v})
    assert len(echelon(real_rows))==88
    sel=z["metric_selector"]["transverse_metric_coupling_violation"]
    d_label,fock=sel["raw_active_label"],sel["Fock_state"]
    n,phase=derivative(d_label,fock)
    val=mul(phase,h[n][tuple(sel["metric_pair"])])
    assert list(map(str,val))==sel["normalized_left"]!=sel["right_from_zero_psi"]
    out={"schema":"11d-einstein-and-hook-full-null-selected-kernel-v1",
         "input_sha256":{k:sha(v) for k,v in files.items()},
         "leading_transverse_Einstein_hook_kernel_dimension_per_minimal_active_column":1,
         "independent_basis_agrees_with_literal_normalization":equality,
         "every_surviving_Einstein_class_is_in_top_radical_degree":16,
         "literal_A3_and_Rarita_of_surviving_line_zero":True,
         "component_evaluation_rank":[44,0,0],
         "metric_derivative_selector_nonzero_witness":sel,
         "physical_selector_kernel_mod_vector_gauge":0,
         "scope":"Nonzero null fibres with fixed strict matter readout and both literal hooks. The rank-one field-valued line is not an irreducible supersymmetry multiplet."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k not in ("input_sha256","scope")})


if __name__=="__main__":
    main()
