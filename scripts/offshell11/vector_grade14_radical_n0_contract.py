#!/usr/bin/env python3
"""Exact PBW-degree-zero contraction in the active Morita multiplicity."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_radical_n0_20261031/receipt.json"


def main():
    if hashlib.sha256(cd.GAMMA.read_bytes()).hexdigest() != cd.GAMMA_SHA:
        raise AssertionError("Clifford frame drift")
    checks = 0
    for state in range(256):
        value = {}
        value[state] = 16  # 2 * 8 I
        for a in range(16):
            c = cd.radial_b(a, 15 - a)
            first, middle = cd.g_act(15 - a, state)
            second, output = cd.g_act(a, middle)
            if first * second:
                value[output] = value.get(output, 0) + c * first * second
            checks += 1
        if any(v != 0 for v in value.values()):
            raise AssertionError(f"N(I) not zero at radical Fock column {state}")
    receipt = {
        "schema": "direct-splitting-grade14-radical-PBW-N0-contract-v1",
        "passed": True,
        "N_formula": "N(X)=8X+(1/2)sum_a c_a g_a X g_(15-a)",
        "N_on_identity_entry_checks": checks,
        "radical_PBW_degree_zero_dimension": 1,
        "Morita_K_N0_character": "44+84|128",
        "Morita_K_16_N0_multiplicity": 0,
        "boundary": "This is PBW degree on End(S_rad), not occupation number on one S_rad Fock factor. It does not decide v1 times K16,N2 or higher-jet longitudinal transfer.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "checks": checks,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
