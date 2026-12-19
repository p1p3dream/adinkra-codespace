#!/usr/bin/env python3
"""Independent spin-8 overlap and constrained-boundary audit."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GATE = BASE / "actual-image-curvature-fourform-grade24-full-image-radical-preimage.json"
PROOF = ROOT / "docs/constrained-construction-outgoing-socle-projector-proof-20260913.md"
TRANSFER = ROOT / "docs/constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md"
OUT = BASE / "actual-image-curvature-fourform-grade24-full-radical-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a: dict[tuple[int,int],int], b: dict[tuple[int,int],int]):
    result={}
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            result[i+k,j+l]=result.get((i+k,j+l),0)+x*y
    return result


def power(base: dict[tuple[int,int],int], n:int):
    result={(0,0):1}
    for _ in range(n):
        result=multiply(result,base)
    return result


def main() -> None:
    gate=json.loads(GATE.read_text())
    proof=PROOF.read_text()
    transfer=TRANSFER.read_text()
    assert gate["passed"] and "right projector onto |q|=6" in proof
    assert "U_1 plus U_16 plus U_9  subset C_sigma" in transfer
    amplitudes={}
    alphas={}
    for j in (6,7,8):
        # N=2 has B=N-8=-6. In Sym^(2j), it is x^(j-6)y^(j+6).
        # Rotate to q axes and read the opposite q=+6 coefficient.
        poly=multiply(power({(1,0):1,(0,1):1},j-6),
                      power({(1,0):1,(0,1):-1},j+6))
        coefficient=poly[(j+6,j-6)]
        amplitude=Fraction(coefficient,2**j)
        # Binomial monomial norms match, since C(2j,j-6)=C(2j,j+6).
        assert comb(2*j,j-6)==comb(2*j,j+6)
        amplitudes[j]=amplitude
        alphas[j]=2*amplitude*amplitude
    assert amplitudes=={6:Fraction(1,64),7:Fraction(-3,32),8:Fraction(1,4)}
    assert alphas=={6:Fraction(1,2048),7:Fraction(9,512),8:Fraction(1,8)}
    assert gate["double_projection_alpha"]=={str(j):str(alphas[j]) for j in (6,7,8)}
    # The full auxiliary sl2 has top spin 8, so every q=+/-6 line lies
    # in one of these three spins, regardless of Spin9 multiplicity.
    assert "range is -8 through8" in proof
    receipt={
      "schema":"p06-grade24-full-radical-independent-audit-v1",
      "passed":True,
      "spin8_polynomial_coefficient":64,
      "spin8_normalized_amplitude":"1/4",
      "spin8_even_double_projection":"1/8",
      "all_spin_amplitudes":{str(j):str(amplitudes[j]) for j in (6,7,8)},
      "universality":"The q^2=36 projector has support only in auxiliary spins6,7,8. On each spin-j isotypic tensor multiplicity, D_N2 P_q6_even D_N2=alpha_j D_N2 is the same one-dimensional sl2 identity tensored with the identity on multiplicity. No Spin9 multiplicity count is needed; F=FP and Fz=z imply F b2=z for the displayed full-source b2.",
      "constrained_gap":"The constructed b2 lies in unrestricted U, not necessarily C_sigma. The known integral C_sigma/full equality covers Morita Spin9 types1,16,9 only. A radical acting on an 84 input can have 16,128,432,768 target types; only 16 is covered. Since I_sigma/sI_sigma need not inject into I/sI, full-image vanishing does not establish actual constrained-image vanishing.",
      "scope":"Independent arithmetic/representation audit of the full-image preimage formula only; no direct F(1) matrix replay, no constrained preimage, and no selector verdict.",
      "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (GATE,PROOF,TRANSFER)},
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
