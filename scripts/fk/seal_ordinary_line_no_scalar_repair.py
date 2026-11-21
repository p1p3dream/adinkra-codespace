#!/usr/bin/env python3
"""Exclude any regular independent-scale repair of the unique ordinary descent line."""
import argparse
import json
from pathlib import Path

from replay_ordinary_null_weyl_dependencies import P,sha


def obj(p):
    return json.loads(p.read_text())


def main():
    x=argparse.ArgumentParser(description=__doc__)
    for n in ("prior","scale","literal_frame_g4","out"):
        x.add_argument(n,type=Path)
    a=x.parse_args()
    prior=obj(a.prior)
    scale=obj(a.scale)
    f=obj(a.literal_frame_g4)
    assert prior["schema"]=="11d-generic-ordinary-descent-line-not-unchanged-offshell-F-v1"
    assert prior["unchanged_descendant_forces_polynomial_Rarita_zero"]
    assert len(prior["generic_kernel"])==1
    assert f["schema"]=="11d-literal-ordinary-G4-H-block-null-characteristic-zero-v1"
    assert f["normalized_null_momentum_B5"]==[1]+[0]*10
    assert f["proved_zero_on_reference_null_G4_highest_row"] and f["readout_routes"]==2618
    assert scale["schema"]=="11d-ordinary-null-scale-G4-kernel-controls-Rarita-v1"
    assert scale["prime"]==P[0]
    assert scale["strictly_transverse_four_form_test_rows"]==84
    assert scale["active_matrix_rank"]==4087 and scale["active_matrix_columns"]==4096
    assert scale["first_prolongation_columns"]==scale["antisymmetric_prolongation_rank"]==144
    assert any(scale["prolongation_selected_minor_determinant"])
    assert scale["G4_zero_forces_every_pair_of_radical_derivatives_to_kill_scale"]
    lower=scale["strict_Rarita_scale_output_has_radical_degree_at_least"]
    assert lower==16 and scale["scale_Rarita_radical_word_counts"][0]==228
    w=prior["null_Rarita_literal_witness"]
    degree=(w["key"]>>16).bit_count()
    assert w["key"]<2**32 and 0<degree<lower
    assert w["coefficient"]=="2816/3"
    o={"schema":"11d-frozen-ordinary-generic-line-no-independent-scale-repair-v1",
       "kernel_basis":prior["generic_kernel"],
       "frame_four_form_zero_on_pinned_null_fibre":True,
       "frame_Rarita_witness_radical_degree":degree,"frame_Rarita_witness":w,
       "scale_Rarita_minimum_radical_degree_if_its_G4_is_zero":lower,
       "no_scalar_completion_satisfies_unchanged_descendant":True,
       "inputs_sha256":{"original_witness_and_descendant":sha(a.prior),"scale":sha(a.scale),
                        "frame_four_form":sha(a.literal_frame_g4)},
       "scope":"Unique fixed-family scalar-gauge descent line with the specified ordinary strict H and scale maps. Any scale coefficient regular at the reference null fibre is allowed, whether or not it is scalar-gauge invariant. No claim about changing the ordinary readouts, adding other fields, or changing the descendant."}
    with a.out.open("x") as z:json.dump(o,z,indent=2,sort_keys=True);z.write("\n")
    print(f"No independent scalar repair: literal frame Rarita witness has radical degree {degree}, scale correction starts at {lower}.")


if __name__=="__main__":
    main()
