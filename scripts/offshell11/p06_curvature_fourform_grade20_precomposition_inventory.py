#!/usr/bin/env python3
"""Exact character inventory around the T composed with P_G curvature map."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, dimension, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GATE = BASE / "actual-image-curvature-fourform-grade24-restricted-curvature-gate.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-precomposition-inventory.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    gate=json.loads(GATE.read_text())
    assert gate["passed"] and gate["homogeneity"].endswith("S_G has n-2(q+2)=20 and scales t^6")
    fourform=Counter(add(*(VECTOR[i] for i in axes)) for axes in itertools.combinations(range(11),4))
    assert decompose(fourform)=={"00010":1} and sum(fourform.values())==330
    channels=[]
    expected=[{"00010":1},{"00100":1},{"20010":2,"00010":2,"10002":1},
              {"00100":1,"20100":1},{"00010":2,"10002":1},{"00100":1},{}]
    for q in range(7):
        n=20+2*q
        source=decompose(tensor(sym_weights(q),fourform))
        target=fixture(n)
        common={name:source[name]*target[name] for name in source.keys()&target.keys()}
        assert common==expected[q]
        assert sum(dimension(name)*multiplicity for name,multiplicity in source.items())==sum(sym_weights(q).values())*330
        channels.append({"momentum_order":q,"theta_level":n,"irreps":common,"hom_dimension":sum(common.values())})
    assert sum(row["hom_dimension"] for row in channels)==13
    receipt={
      "schema":"p06-grade20-fourform-precomposition-inventory-v1",
      "passed":True,
      "grade":"n-2q=20",
      "source":"unrestricted four-form Lambda4 V (330), symmetric polynomial momentum order q",
      "hom_channels":channels,
      "total_hom_dimension":13,
      "known_curvature_submodule_line":"S_G=T composed with P_G occupies q2 theta24, q3 theta26, q4 theta28, q5 theta30 channels with coefficients [-3,-10,24,154] after P_G^2=s P_G and i_p P_G=s i_p; q0/q1 vanish for this line",
      "known_line_formula":"-3 (L^3/3!) Z4(P_G A) -10 s (L^2/2!) Z3(i_p A) +24 s L Z4(P_G A) +154 s^2 Z3(i_p A)",
      "algebraic_gauge_descent":"For A=epsilon B or A=iota C, P_G A=0 in R, so S_G(A)=0 in R; equivalently direct T of these gauge inputs need not vanish",
      "boundary":"Character counts do not certify exact Clebsch maps, source C_sigma membership, selector repair, or a complete gauge-descending grade20 kernel. The 13-dimensional ambient Hom space is not a 13-dimensional constrained-source space.",
      "input_sha256":{str(GATE.relative_to(ROOT)):sha(GATE),
                      "scripts/offshell11/p06_psi_q2_hom_inventory.py":sha(ROOT/"scripts/offshell11/p06_psi_q2_hom_inventory.py"),
                      "scripts/offshell11/p06_curvature_fourform_grade26_hom_independent.py":sha(ROOT/"scripts/offshell11/p06_curvature_fourform_grade26_hom_independent.py")},
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
