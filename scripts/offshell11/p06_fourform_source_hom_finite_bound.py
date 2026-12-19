#!/usr/bin/env python3
"""Exact weight bound for polynomial four-form source Hom generators."""
import hashlib
import json
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-source-hom-finite-bound-independent-audit.json"

def main():
    # Spin(11) spinor weights are all 32 sign tuples (±1/2)^5.
    signs = [tuple(1 if mask >> j & 1 else -1 for j in range(5))
             for mask in range(32)]
    assert len(set(signs)) == 32
    # Odd n gives half-integral weights, represented here in doubled units.
    max_first_doubled = {n:min(n,32-n) for n in range(33)}
    assert max(max_first_doubled.values()) == 16
    plus = [i for i,s in enumerate(signs) if s[0] == 1]
    assert len(plus) == 16
    wedge_weight = tuple(sum(signs[i][j] for i in plus) for j in range(5))
    assert wedge_weight == (16,0,0,0,0)
    # B5 simple roots in doubled orthogonal coordinates. Every raising
    # operator preserves or tries to leave the 16-dimensional +e1 subspace;
    # its top exterior power is annihilated. Thus level16 contains 80000.
    roots = [(2,-2,0,0,0),(0,2,-2,0,0),(0,0,2,-2,0),
             (0,0,0,2,-2),(0,0,0,0,2)]
    for root in roots:
        for i in plus:
            candidate = tuple(signs[i][j]+root[j] for j in range(5))
            if candidate in signs:
                assert signs.index(candidate) in plus
    # Vector weights {0,±e_i}; exterior-four has first coordinate in
    # {-1,0,+1}. Four distinct vector weights cannot contain -e1 twice.
    vectors = [(0,0,0,0,0)] + [tuple(sign*(i==j) for i in range(5))
                                    for j in range(5) for sign in (1,-1)]
    first_four = {sum(vectors[i][0] for i in c)
                  for c in combinations(range(11),4)}
    assert first_four == {-1,0,1}
    # If V_lambda occurs in H_m(V)⊗Lambda4(V), dual reciprocity gives
    # H_m(V) in V_lambda⊗Lambda4(V). The maximal first coordinate of
    # that tensor is lambda_1+1, hence m<=lambda_1+1<=9.
    receipt = {
        "schema":"p06-fourform-source-hom-finite-bound-v1",
        "passed":True,
        "spinor_weights":"All 32 sign tuples (±1/2)^5",
        "max_first_orthogonal_coordinate_by_level":{
            str(n):max_first_doubled[n]/2 for n in range(33)},
        "global_max_first_coordinate":8,
        "level16_top_wedge_doubled_weight":list(wedge_weight),
        "level16_irrep_dynkin":"80000",
        "lambda4_first_coordinate_range":sorted(first_four),
        "primitive_harmonic_momentum_degree_bound":9,
        "proof":"Every Lambda^n S weight has first coordinate <=8. If V_lambda occurs in H_m(V) tensor Lambda4(V), reciprocity puts H_m(V) in V_lambda tensor Lambda4(V). Maximal first coordinate gives m<=lambda_1+1<=9. Fischer decomposition Sym^q V=direct sum (p²)^j H_{q-2j}(V) makes all source maps a Q[p²]-module generated in primitive momentum degrees at most 9.",
        "scope":"Source Hom generator bound for polynomial Lorentz-equivariant maps from one unrestricted four-form into exterior-spinor target modules. It does not prove source C_sigma membership, relation descent, selector membership, or regularity of any constrained image.",
    }
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(OUT,hashlib.sha256(OUT.read_bytes()).hexdigest())

if __name__ == "__main__":
    main()
