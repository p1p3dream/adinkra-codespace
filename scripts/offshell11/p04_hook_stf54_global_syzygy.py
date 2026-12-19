#!/usr/bin/env python3
"""Finite Q[p] presentation of transverse tracefree symmetric gauge parameters."""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from p04_hook_stf54_275_compensator import tracefree65_basis

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "hook_stf54_global_syz.sing"
OUT = BASE / "hook_stf54_global_syz.json"


def matrix_source():
    basis = tracefree65_basis()
    lines = ["ring r=0,(p0,p1,p2,p3,p4,p5,p6,p7,p8,p9,p10),dp;",
             "matrix M[11][65];"]
    for j, h in enumerate(basis, 1):
        for i in range(11):
            terms = [(int(h[a, i]), a) for a in range(11) if h[a, i]]
            if terms:
                expression = "".join(("+" if z > 0 else "-") + str(abs(z)) + "*p" + str(a)
                                     for z, a in terms).lstrip("+")
                lines.append(f"M[{i+1},{j}]={expression};")
    return lines


def run(source):
    result = subprocess.run(["Singular", "-q"], input=source, text=True,
                            capture_output=True, check=True)
    assert "?" not in result.stdout and "?" not in result.stderr, (result.stdout, result.stderr)
    return result.stdout.strip().splitlines()


def main():
    prefix = matrix_source()
    checks = [
        "module K=minbase(syz(M)); module L=minbase(syz(K)); module N=minbase(syz(L));",
        'print("COUNTS"); print(ncols(K)); print(ncols(L)); print(ncols(N));',
        "int kd1=0; int kd2=0; int ld1=0; int ld2=0; int j;",
        "for(j=1;j<=ncols(K);j++){if(deg(K[j])==1){kd1=kd1+1;} if(deg(K[j])==2){kd2=kd2+1;}}",
        "for(j=1;j<=ncols(L);j++){if(deg(L[j])==1){ld1=ld1+1;} if(deg(L[j])==2){ld2=ld2+1;}}",
        'print("DEGREES"); print(kd1); print(kd2); print(ld1); print(ld2);',
        "matrix Z=M*K; int nonzero=0; int i;",
        "for(i=1;i<=nrows(Z);i++){for(j=1;j<=ncols(Z);j++){if(Z[i,j]!=0){nonzero=nonzero+1;}}}",
        'print("COMPOSITION"); print(nonzero);',
        "matrix E=K; for(i=1;i<=11;i++){if(i==1 || i==2){E=subst(E,var(i),1);}else{E=subst(E,var(i),0);}}",
        'print("NULLRANK"); print(rank(E));',
        "quit;",
    ]
    source = "\n".join(prefix + checks) + "\n"
    SOURCE.write_text(source)
    lines = run(source)
    assert lines == ["COUNTS", "1144", "5005", "11583", "DEGREES", "0", "1144", "5005", "0", "COMPOSITION", "0", "NULLRANK", "54"], lines
    mutated = "\n".join(prefix + [
        "int i; for(i=1;i<=11;i++){M[i,1]=0;}",
        "module K=minbase(syz(M)); print(ncols(K)); quit;"]) + "\n"
    mutation = run(mutated)
    assert mutation == ["1091"], mutation
    result = {
        "passed": True,
        "coefficient_ring": "Q[p0,p1,p2,p3,p4,p5,p6,p7,p8,p9,p10]",
        "parameter_presentation": "P=ker(C), C: R^65 -> R^11, C(h)_b=p^a h_ab with h tracefree",
        "minimal_P_generator_count": 1144,
        "minimal_P_generator_polynomial_degree": 2,
        "minimal_first_relation_count": 5005,
        "minimal_first_relation_coefficient_degree": 1,
        "next_syzygy_generator_count": 11583,
        "C_times_generator_nonzero_cells": 0,
        "global_generator_evaluation_rank_at_null_e0_plus_e1": 54,
        "mutation_zero_first_C_column_generator_count": 1091,
        "exact_sequence_prefix": "R(-3)^5005 -> R(-2)^1144 -> P -> 0",
        "representation_interpretation": "The 1144 generators match the 11D Weyl tensor dimension and the double-curl h_ab=p^c p^d W_acbd. This identification uses irreducibility and a nonzero natural map; the computation certifies the module counts, not a printed 1144-column Clebsch tensor.",
        "singular_source_sha256": hashlib.sha256(source.encode()).hexdigest(),
        "singular_stdout_sha256": hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": "Finite global polynomial parameter-module presentation. It does not by itself certify the auxiliary graph Q action or full off-shell closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: result[k] for k in ("minimal_P_generator_count", "minimal_first_relation_count", "next_syzygy_generator_count")})


if __name__ == "__main__":
    main()
