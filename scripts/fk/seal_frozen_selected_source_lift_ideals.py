#!/usr/bin/env python3
"""Bind the actual frozen source extensions to the exact multiplier tests."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


def seal(root, quadratic):
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    paths={
        "quadratic_universal_reachability":quadratic,
        "central_nonsplitting":root/"physical-fk-frozen-central-null-nonsplitting-20261120/sealed.json",
        "actual_torsion_extension":root/"physical-fk-frozen-selected-equation-torsion-extension-20261120/sealed.json",
        "right_commutant":d/"frozen-selected-shell-commutant-20261120/exact.json",
        "first_jet":root/"physical-fk-frozen-arbitrary-base-universal-test-20261120/exact.json",
    }
    raw={k:v.read_bytes() for k,v in paths.items()}
    z={k:json.loads(v) for k,v in raw.items()}
    q=z["quadratic_universal_reachability"]
    assert q["schema"]=="11d-frozen-universal-reachability-exact-quadratic-annihilator-v1"
    assert q["exact_uniform_power"]==2 and q["arbitrary_central_coefficient_modules"]
    assert q["unchanged_source_and_selected_equations"] and not q["independent_off_shell_K_constructed"]
    t=z["actual_torsion_extension"]
    assert t["schema"]=="11d-selected-equation-normal-torsion-extension-v1"
    assert t["smooth_fibre_selected_rank"]==256
    ts=sha256(raw["actual_torsion_extension"]).hexdigest()
    ns=z["central_nonsplitting"]
    assert ns["input_sha256"]["torsion_extension"]==ts
    assert not ns["selected_frozen_extension"]["central_split_over_polynomial_shell"]
    assert ns["ordinary_vertex_extension_annihilator_ideal"]["Einstein"]=="m^2"
    assert ns["independent_Einstein_double_translation_checks"]==44*9*9
    right=z["right_commutant"]
    assert right["generic_central_rank"]==256 and right["generic_active_Clifford_algebra_dimension"]==256**2
    assert right["literal_sector_ranks"]=={"Einstein":44,"Maxwell":84,"Rarita":128}
    for row in t["bound_inputs"].values():
        path=root/row["path"]
        v=path.read_bytes()
        assert sha256(v).hexdigest()==row["sha256"]
        raw["torsion:"+row["path"]]=v
    w=json.loads(raw["torsion:"+t["bound_inputs"]["preserved_A3_no_split"]["path"]])
    assert w["no_split_after_any_source_quotient_that_preserves_literal_A3"]
    assert z["first_jet"]["null_line_jet_order"]==2
    assert z["first_jet"]["nonzero_linear_multiple_classes_at_least"]==44
    return {
        "schema":"11d-frozen-selected-source-extension-multiplier-ideals-v1",
        "inputs_sha256":{k:sha256(v).hexdigest() for k,v in raw.items()},
        "central_over_shell":{
            "unquotiented_selected_source_exact_annihilator":"m^2",
            "quotient_by_reduced_potential_invisible_source_exact_annihilator":"m^2",
            "full_normal_torsion_quotient_only_possible_annihilators":["m","m^2"],
            "full_normal_torsion_quotient_exponent_decided":False,
            "intermediate_lower_bound_pushout":"ordinary top-volume Einstein potential extension",
        },
        "right_PBW_over_shell":{
            "full_normal_torsion_quotient_exact_annihilator":"0",
            "unquotiented_and_intermediate_exact_annihilators":"0",
            "image_of_liftable_endomorphisms_inside_target_endomorphism_ring":"0",
            "target_endomorphism_ring":"S/(q)",
        },
        "right_PBW_over_full_momentum_ring_annihilator":"(q)",
        "higher_normal_torsion_same_full_quotient_multiplier_ideals":True,
        "independent_ordinary_K_constructed":False,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","quadratic","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    out=seal(a.root,a.quadratic)
    with a.output.open("x") as f:
        json.dump(out,f,indent=2,sort_keys=True)
        f.write("\n")
    print(out["central_over_shell"],out["right_PBW_over_shell"],flush=True)
