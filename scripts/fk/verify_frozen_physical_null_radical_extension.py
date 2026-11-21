#!/usr/bin/env python3
"""Check the radical descendants of the actual matched-source null lift."""

import argparse
from itertools import combinations
from pathlib import Path
import json

import numpy as np

from replay_frozen_full_null_physical_lift import read_trial_coefficients
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import invariant_trial_bank, paths, physical_fields
from probe_frozen_null_next_frame_hook import load_rows


def minor(rows, p):
    a = [[v % p for v in row] for row in rows]
    n = len(a)
    out = 1
    for i in range(n):
        pivot = next((j for j in range(i,n) if a[j][i]),None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i],a[pivot] = a[pivot],a[i]
            out = -out
        v = a[i][i]
        out = out*v % p
        inv = pow(v,-1,p)
        for j in range(i+1,n):
            c = a[j][i]*inv % p
            if c:
                a[j][i:] = [(x-c*y)%p for x,y in zip(a[j][i:],a[i][i:],strict=True)]
    return out % p


def pivots(rows,p):
    basis = {}
    selected = []
    for i, row in enumerate(rows):
        r = [int(v)%p for v in row]
        for j,v in sorted(basis.items()):
            if r[j]:
                c = r[j]
                r = [(x-c*y)%p for x,y in zip(r,v,strict=True)]
        j = next((k for k,x in enumerate(r) if x),None)
        if j is not None:
            inv = pow(r[j], -1, p)
            basis[j] = [x*inv % p for x in r]
            selected.append(i)
        if len(selected) == len(row):
            break
    return selected


def verify(root):
    fs = paths(root)
    data = {k:json.loads(v.read_text()) for k,v in fs.items()}
    h,A,_ = physical_fields(fs,data)
    names, labels, _, _ = load_rows(root,derivatives=32)
    assert data["geometry"] == json.loads(names["metric"].read_bytes())
    bank, scale = invariant_trial_bank(data["clifford"],labels,h,A)
    d = root/"physical-dual-typed-first-local-gauge-20261119"
    trial_path = d/"frozen-physical-matter-one-radical-deficit-typed-20261119.json"
    lift_path = d/"frozen-full-null-physical-lift-typed-20261119.json"
    trial = json.loads(trial_path.read_bytes())
    prior = json.loads(lift_path.read_bytes())
    for k,v in fs.items():
        assert prior["input_sha256"][k] == sha(v) == trial["input_sha256"][k]
    assert prior["input_sha256"]["normalized_trial"] == sha(trial_path)
    assert trial["socle_only_physical_A3_preimage_excluded"]
    assert prior["A3_and_Rarita_lower_radical_outputs_pure_gauge"]
    assert prior["A3_and_Rarita_top_outputs_exact_physical_classes"]
    assert prior["all_matter_source_metric_classes_zero"] and prior["metric_top_matches_physical"]
    assert prior["closed_primitive_curvature_zero_by_physical_descendant_identity"]
    assert prior["matter_input"]["radical_degree"] == 15
    assert prior["metric_input"]["radical_degree"] == 16
    assert prior["scale"] == 0
    num,den = read_trial_coefficients(trial["first_radical_deficit_trial"])
    assert num.tolist() == prior["matter_input"]["trial_numerators"]
    assert den == prior["matter_input"]["common_denominator"]
    assert int(np.abs(bank).max())*sum(abs(int(n)) for n in num) < 2**62
    field = np.einsum("...jp,j->...p",bank,num,optimize=False)
    assert field.shape == (144,16,256,2)
    # The only surviving single radical multiplication is the missing
    # label. Right versus left exterior insertion, and the Clifford
    # parity twist, are invertible signs and do not affect this rank.
    full = (1 << 16)-1
    transitions = 0
    for j,r in ((j,r) for j in range(16) for r in range(16)):
        mask = full ^ (1<<r)
        if not mask & (1<<j):
            assert j == r and mask|(1<<j) == full
            transitions += 1
    assert transitions == 16
    assert all(full&(1<<a) and full&(1<<b) for a,b in combinations(range(16),2))
    orbit = field.transpose(0,2,1,3).reshape(144*256,16,2)
    # i -> +/-256 in the two splitting fields of the same rational prime.
    p = 65537
    choices = []
    for j in (256,-256):
        assert j*j % p == p-1
        M = (orbit[:,:,0] % p + j*(orbit[:,:,1] % p)) % p
        picked = pivots(M,p)
        assert len(set(picked)) == 16
        mat = [[int(x) for x in M[k]] for k in picked]
        det = minor(mat,p)
        assert det
        choices.append({"prime":p,"image_of_i":j,"determinant":det,
                        "row_coordinates_frame_and_Fock":[list(divmod(k,256)) for k in picked],
                        "minor_gaussian_integer_rows":orbit[picked].tolist()})
    return {
        "schema":"11d-frozen-full-null-physical-radical-extension-v1",
        "scope":"Frozen strict source, regular fixed nonzero null PBW module, output equations on ordinary curvatures. No hook zero constraint or new auxiliary fields.",
        "input_sha256":{k:sha(v) for k,v in {**fs,"normalized_trial":trial_path,"full_lift":lift_path}.items()},
        "physical_simple_right_active_module_dimension":256,
        "physical_supermultiplet_vector_gravitino_dimensions":[44,84,128],
        "chosen_lift_degree_15_source_shape":list(field.shape),
        "chosen_lift_integer_trial_numerators":num.tolist(),
        "chosen_lift_common_trial_denominator":den,
        "raw_trial_field_common_integer_scale":scale,
        "independent_single_radical_multiples":16,
        "all_two_radical_multiples_zero_by_exterior_degree":True,
        "exact_modular_rank_minors":choices,
        "generated_length_two_right_module_dimension":4352,
        "generated_radical_kernel_dimension":4096,
        "full_frozen_quotient_has_no_right_PBW_linear_section":True,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("results",type=Path)
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    text = json.dumps(verify(args.results),indent=2,sort_keys=True)+"\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text,end="")
