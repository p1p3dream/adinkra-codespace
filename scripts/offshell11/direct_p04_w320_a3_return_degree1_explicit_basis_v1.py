#!/usr/bin/env python3
"""Exhibit two independent spatially active degree-one W320 returns."""

import hashlib
import json
from pathlib import Path

from certify_charge_channel_basis import product
from direct_splitting_p04_w320_projected_gauge_rank_search import projected
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INVENTORY = BASE / "w320_a3_return_degree1_spatial_kernel_v1.json"
OUT = BASE / "w320_a3_return_degree1_explicit_basis_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def action(axes):
    result = gate.C
    for axis in axes:
        result = product(result, gate.G[axis])
    return result


def response(w, triple, charge):
    interior = contraction = 0
    full = action(triple)
    for u in range(11):
        if u in triple:
            remainder = tuple(axis for axis in triple if axis != u)
            act = action(remainder + (0,))
            sign = (-1 if triple.index(u) % 2 else 1) * gate.ETA[u]
            for spin in range(32):
                value = w[32 * u + spin]
                if value and act[spin][0] == charge:
                    interior += sign * value * act[spin][1]
        if u == 0:
            for spin in range(32):
                value = w[spin]
                if value and full[spin][0] == charge:
                    contraction += value * full[spin][1]
    return [interior, contraction]


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"] and inventory["spatially_active_momentum_linear_return_dimension"] == 2
    triple = (1, 2, 3)
    charge = 0
    witnesses = []
    for vector in (0, 1):
        raw = [0] * 352
        raw[32 * vector + 1] = 1
        projected_input = projected(raw)
        witnesses.append({
            "charge": charge,
            "spatial_A3_triple": list(triple),
            "W320_input": [vector, 1],
            "eleven_times_projected_return_pair": response(projected_input, triple, charge),
        })
    rows = [item["eleven_times_projected_return_pair"] for item in witnesses]
    assert rows == [[3, -10], [-8, 1]]
    determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    assert determinant == -77
    result = {
        "schema": "direct-p04-w320-a3-return-degree1-explicit-basis-v1",
        "passed": True,
        "momentum": "e0",
        "return_basis": [
            "R_interior: sum_{u in J} (-1)^position eta[u] (C Gamma_{J\\u} Gamma_p)_{spin,charge} W_u, with J an ordered three-form triple",
            "R_contraction: (C Gamma_J)_{spin,charge} (p dot W), at p=e0 represented by W_0 up to an overall metric sign",
        ],
        "projector_scale": 11,
        "witnesses": witnesses,
        "two_by_two_determinant": determinant,
        "completeness": "Both displayed tensors are Lorentz equivariant and degree one in momentum. Their nonzero 2x2 minor proves independence on the spatial W320 output. The independently proved spatial quotient dimension two makes them a complete basis of that quotient, modulo the pure p-wedge channel.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(gate.__file__), Path(__file__))},
        "scope": "Explicit basis of the spatially active degree-one W320-to-A3 return space at nonnull momentum. No auxiliary-to-W320 source, gauge descent or closure equation is solved.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), determinant)


if __name__ == "__main__":
    main()
