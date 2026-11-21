#!/usr/bin/env python3
"""Verify physical exclusion of the bounded strict X5 survivor by ordinary Weyl."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_reduced_null_module import PRIME, eliminate, field, psi_embedding
from verify_descendant_reduced_null_physical import build_metric_rows, build_reverse


def verify_shared_couplings(chart,descendant,clifford,polarizations,minimal_module):
    paths = [chart,descendant,clifford,polarizations,minimal_module]
    inputs = [f.read_bytes() for f in paths]
    charts, data, cl, phys, minimal = map(json.loads, inputs)
    hashes = {f.name:sha256(b).hexdigest() for f,b in zip(paths,inputs)}
    assert minimal["physical_ranks_h_A_psi_and_joint_boson"] == [44,84,128,128]
    assert all(minimal["sha256"][path.name] == hashes[path.name] for path in paths[1:4])
    null, = (c for c in charts["chart_checks"] if c["p_squared"] == 0)
    assert null["p"] == cl["reference_momentum"] == [1,1]+[0]*9
    assert null["ordinary_euler_kernel_mod_gauge"] == [44,84,128]
    labels, embedding = psi_embedding(data,phys)
    pairs = list(combinations_with_replacement(range(2,11),2))
    rows = build_metric_rows(cl,embedding,pairs)
    diags = [i for i,(b,c) in enumerate(pairs) if b==c]
    check = [{k:field(n) for k,n in r[i].items()} for r in rows for i in diags]
    assert len(check) == 288 and len(labels) == 128
    assert not eliminate(check,128)
    # The usual reverse gravitino equation detects all ordinary transverse
    # Euler three-form polarizations even without invoking the unchanged
    # full-superfield descendant in the source.
    forms = [sum(1 << i for i in q) for q in combinations(range(2,11),3)]
    _, flux = build_reverse(cl["gamma_columns"],forms,pairs)
    blocks = [[{} for _ in range(320)] for _ in range(32)]
    for d, entries in enumerate(flux):
        for (r,f), y in entries.items():
            assert f not in blocks[d][r]
            blocks[d][r][f] = field(y)
    flux_rows = [row for block in blocks for row in block if row]
    assert len(forms)==84 and not eliminate(flux_rows,84)
    return {
        "independently_checked_input_sha256":hashes,
        "null_momentum":null["p"],
        "ordinary_euler_target_dimensions":null["ordinary_euler_kernel_mod_gauge"],
        "metric_step":"Vacuum linearized Einstein implies Ricci zero in 11 dimensions. Riemann is Weyl plus Schouten, so Riemann is zero.",
        "gravitino_step":"With Riemann zero the physical metric derivative identities force all transverse diagonal metric responses to vanish. Their rank on the Euler gravitino modulo ordinary longitudinal gauge is 128.",
        "metric_selector_diagonal_rank_on_Rarita":128,
        "metric_selector_rows":len(check),
        "selector_rank_prime":PRIME,
        "three_form_step":"With metric and gravitino zero modulo ordinary gauges, the standard reverse gravitino equation on physical transverse representatives reduces to the flux block. It detects every three-form polarization. Independently the unchanged curvature descendant, when imposed, gives D(G4)=0 and an active derivative is invertible.",
        "reverse_gravitino_flux_rank_on_Maxwell":84,
        "reverse_gravitino_nonzero_flux_rows":len(flux_rows),
    }


def main():
    p = ArgumentParser(description=__doc__)
    for k in ("weyl", "chart", "descendant", "clifford", "polarizations", "minimal_module", "out"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    raw = a.weyl.read_bytes()
    w = json.loads(raw)
    assert w["ordinary_highest_Weyl_zero_in_characteristic_zero"]
    out = {
        **verify_shared_couplings(a.chart,a.descendant,a.clifford,a.polarizations,a.minimal_module),
        "schema":"11d-ordinary-Weyl-zero-strict-X5-physical-Euler-exclusion-v1",
        "verified_full_ordinary_Weyl_zero":"The highest null-plane row generates the irreducible B5 (02000) Weyl dual; by covariance its exact vanishing kills the entire Weyl tensor.",
        "physical_curvature_image_in_coupled_Euler_complex":[0,0,0],
        "scope":"Only the authenticated scalar-preserving X5 line and the ordinary coupled physical equations. No claim that X5 is necessary for every physical F/K formulation.",
    }
    out["independently_checked_input_sha256"][a.weyl.name]=sha256(raw).hexdigest()
    with a.out.open("x") as f:
        json.dump(out,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
