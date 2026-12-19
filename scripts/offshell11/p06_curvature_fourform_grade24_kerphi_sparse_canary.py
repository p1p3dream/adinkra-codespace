#!/usr/bin/env python3
"""Eight-term exact ker(Phi) canary for the grade24 first-descendant gate."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PAYLOAD = ROOT / "results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade24-kerphi-sparse-canary.json"
STEP = struct.Struct("<ii")
PAIRS = list(itertools.combinations(range(11), 2))
FORMS = list(itertools.combinations(range(11), 4))
PHI_START = 8 + 55*55*32*8
# Coefficients are in the GRAVPOL1 physical orthogonal basis, not the split D basis.
KAPPA = [(36, 0, 1), (8, 31, -1), (10, 19, 1), (15, 25, -1),
         (21, 21, -1), (38, 12, 1), (43, 6, -1), (49, 10, 1)]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def phi_column(blob: bytes, form: int, spinor: int) -> dict[tuple[int, int], int]:
    result = {}
    for pair in range(55):
        spin, coefficient = STEP.unpack_from(blob, PHI_START + ((pair*330+form)*32+spinor)*8)
        if coefficient:
            result[(pair, spin)] = coefficient
    return result


def total_phi(blob: bytes, terms: list[tuple[int, int, int]]) -> dict[tuple[int, int], int]:
    result: dict[tuple[int, int], int] = {}
    for form, spinor, factor in terms:
        for cell, value in phi_column(blob, form, spinor).items():
            result[cell] = result.get(cell, 0) + factor*value
    return {key: value for key, value in result.items() if value}


def wedge(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, tuple[int, ...]]:
    if len(set(a+b)) < len(a)+len(b):
        return 0, ()
    return (-1 if sum(i>j for i in a for j in b)%2 else 1), tuple(sorted(a+b))


def curvature(form: tuple[int, ...]) -> dict[tuple[int, ...], int]:
    # p^a=(1,1,0,...), p_a=(-1,1,0,...), eta=(-,+,...,+).
    contracted: dict[tuple[int, ...], int] = {}
    for position, index in enumerate(form):
        if index in (0, 1):
            reduced = form[:position]+form[position+1:]
            contracted[reduced] = contracted.get(reduced,0) + (-1 if position%2 else 1)
    out: dict[tuple[int, ...], int] = {}
    for word, value in contracted.items():
        for index, coefficient in ((0,-1),(1,1)):
            phase, result = wedge((index,),word)
            if phase:
                out[result] = out.get(result,0)+coefficient*phase*value
    return {word:value for word,value in out.items() if value}


def main() -> None:
    blob = PAYLOAD.read_bytes()
    assert blob[:8] == b"GRAVPOL1" and len(blob) == PHI_START + 55*330*32*8
    assert FORMS[36] == (0,2,3,4)
    assert len(total_phi(blob, KAPPA)) == 0
    assert total_phi(blob, KAPPA[:-1])
    # The physical curvature is spinor-valued and nonzero, so the witness is
    # not vacuous after precomposition with P_G.
    physical: dict[tuple[int, tuple[int,...]], int] = {}
    for form, spinor, factor in KAPPA:
        for output, coefficient in curvature(FORMS[form]).items():
            cell = (spinor, output)
            physical[cell] = physical.get(cell, 0) + factor*coefficient
    physical = {cell:value for cell,value in physical.items() if value}
    assert len(physical) == 8
    assert all(not curvature(FORMS[form]) for form,_,_ in KAPPA if 0 in FORMS[form] and 1 in FORMS[form])
    assert sorted(set(spin for spin,_ in physical)) == [0,6,10,12]
    receipt = {
        "schema": "p06-grade24-kerphi-sparse-canary-v1",
        "passed": True,
        "basis": "GRAVPOL1 physical orthogonal vector basis eta=(-,+,...,+), four-form enumeration lexicographic, spinor indices 0..31",
        "kappa_terms": [{"form_index":a,"four_form":FORMS[a],"spinor":sp,"coefficient":c} for a,sp,c in KAPPA],
        "phi_image_nonzero_cells": 0,
        "mutation_remove_last_nonzero_cells": len(total_phi(blob,KAPPA[:-1])),
        "null_momentum": "p^a=(1,1,0,...), p_a=(-1,1,0,...), p^2=0",
        "p_g_kappa_nonzero_cells": len(physical),
        "p_g_kappa_support": [[sp,*form,value] for (sp,form),value in sorted(physical.items())],
        "scope": "This is a nontrivial eight-term vector in ker(Phi/30) whose old curvature input is nonzero. It does not evaluate Q T P_G kappa or its intrinsic null-image class; the H R_Phi gate remains open.",
        "input_sha256": {str(PAYLOAD.relative_to(ROOT)):sha(PAYLOAD)},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
