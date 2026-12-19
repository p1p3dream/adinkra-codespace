#!/usr/bin/env python3
"""Two natural 275-to-W1760 maps and one W1760-to-hook low slice."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from certify_charge_channel_basis import product
from p04_aux65_composition_screen import ETA, gamma_data
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis
from p04_hook_gauge_extension_rank import INDEX, insert, new54_columns, old_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "w1760_275_low_slice.json"
G, C = gamma_data()
CG = [product(C, G[a]) for a in range(11)]


def hval(h, a, b):
    return h.get(tuple(sorted((a, b))), 0)


def tensor275(p, h):
    pcov = {a: ETA[a] * value for a, value in p.items()}
    out = np.zeros((11, 11, 11), dtype=np.int64)
    for a in range(11):
        for b in range(11):
            for c in range(11):
                out[a, b, c] = (pcov.get(a, 0) * hval(h, b, c)
                                + pcov.get(b, 0) * hval(h, a, c)
                                + pcov.get(c, 0) * hval(h, a, b))
    assert all(sum(ETA[a] * out[a, a, c] for a in range(11)) == 0 for c in range(11))
    return out


def gamma_trace(chi):
    out = np.zeros((11, 32), dtype=np.int64)
    for b in range(11):
        for a in range(11):
            for spin in np.flatnonzero(chi[a, b]):
                target, sign = G[a][int(spin)]
                out[b, target] += ETA[a] * int(chi[a, b, spin]) * sign
    return out


def project1760(raw):
    assert np.array_equal(raw, np.swapaxes(raw, 0, 1))
    assert all(sum(ETA[a] * raw[a, a, spin] for a in range(11)) == 0 for spin in range(32))
    trace = gamma_trace(raw)
    assert all(sum(ETA[b] * G[b][spin][1] * trace[b, spin]
                   for b in range(11) for spin in range(32)
                   if G[b][spin][0] == target) == 0 for target in range(32))
    out = 13 * raw.copy()
    for a in range(11):
        for b in range(11):
            for spin in np.flatnonzero(trace[b]):
                target, sign = G[a][int(spin)]
                out[a, b, target] -= int(trace[b, spin]) * sign
            for spin in np.flatnonzero(trace[a]):
                target, sign = G[b][int(spin)]
                out[a, b, target] -= int(trace[a, spin]) * sign
    assert not np.any(gamma_trace(out))
    return out


def source275(T, p, alpha, kind):
    raw = np.zeros((11, 11, 32), dtype=np.int64)
    for a in range(11):
        for b in range(11):
            for c in range(11):
                z = int(T[a, b, c])
                if not z:
                    continue
                if kind == 0:
                    raw[a, b, alpha] += p.get(c, 0) * z
                else:
                    for d, pd in p.items():
                        spin, sign = product(G[d], G[c])[alpha]
                        raw[a, b, spin] += pd * ETA[c] * z * sign
    return project1760(raw)


def return_hook(chi, beta):
    out = {}
    for v in range(11):
        for a in range(11):
            for b in range(a + 1, 11):
                z = 0
                for spin in np.flatnonzero(chi[v, b]):
                    target, sign = CG[a][int(spin)]
                    if target == beta:
                        z += int(chi[v, b, spin]) * sign
                for spin in np.flatnonzero(chi[v, a]):
                    target, sign = CG[b][int(spin)]
                    if target == beta:
                        z -= int(chi[v, a, spin]) * sign
                if z:
                    for key, coeff in projected_hook_basis(v, a, b).items():
                        out[key] = out.get(key, 0) + ETA[v] * z * coeff
    return {key: z for key, z in out.items() if z}


def main():
    cases = [
        ("nonnull_transverse", {0: 1}, {(1, 2): 1}),
        ("null_transverse", {0: 1, 1: 1}, {(2, 3): 1}),
        ("null_mixed", {0: 1, 1: 1}, {(0, 2): 1, (1, 2): -1}),
    ]
    old = {}
    for col in old_columns():
        insert(old, col)
    ext = {k: dict(v) for k, v in old.items()}
    for col in new54_columns():
        insert(ext, col)
    assert len(old) == 55 and len(ext) == 109
    outputs = []
    for name, p, h in cases:
        assert all(sum(p.get(a, 0) * hval(h, a, b) for a in range(11)) == 0 for b in range(11))
        T = tensor275(p, h)
        row = {"case": name, "p_squared": sum(ETA[a] * v * v for a, v in p.items()), "channels": []}
        for kind in (0, 1):
            chi = source275(T, p, 0, kind)
            returned = return_hook(chi, 0)
            reduced_old = dict(returned)
            reduced_new = dict(returned)
            for basis, values in ((old, reduced_old), (ext, reduced_new)):
                indexed = {INDEX[key]: z for key, z in values.items()}
                for pivot in sorted(basis):
                    factor = indexed.get(pivot, 0)
                    if factor:
                        for target, coefficient in basis[pivot].items():
                            value = indexed.get(target, 0) - factor * coefficient
                            if value:
                                indexed[target] = value
                            else:
                                indexed.pop(target, None)
                values.clear()
                values.update(indexed)
            row["channels"].append({"kind": kind, "projected_W_nonzero_cells": int(np.count_nonzero(chi)),
                                    "return_hook_nonzero_cells": len(returned),
                                    "return_mod_old_hook_gauge_nonzero_cells": len(reduced_old),
                                    "return_mod_extended_hook_gauge_nonzero_cells": len(reduced_new),
                                    "first_projected_W_cells": [[int(x) for x in idx] + [int(chi[tuple(idx)])]
                                                               for idx in np.argwhere(chi)[:5]]})
        outputs.append(row)
    assert outputs[2]["channels"][0]["projected_W_nonzero_cells"] == 0
    assert outputs[2]["channels"][1]["projected_W_nonzero_cells"] > 0
    result = {
        "passed": True,
        "channels": ["Pi1760(p^c T_abc epsilon)", "Pi1760(T_abc slash(p) Gamma^c epsilon)"],
        "projector": "13 Pi1760 chi_ab=13 chi_ab-Gamma_a t_b-Gamma_b t_a, t_b=Gamma^a chi_ab",
        "return": "P_hook[(C Gamma_a)_beta,s chi_vb,s -(C Gamma_b)_beta,s chi_va,s]",
        "cases": outputs,
        "scope": "Small exact source/return canary for the 275 compensator and W1760. It does not establish the complete Hom2 basis, gauge descent, or A-A closure on the old hook429 block.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print([(x["case"], [(c["projected_W_nonzero_cells"], c["return_hook_nonzero_cells"])
                         for c in x["channels"]]) for x in outputs])


if __name__ == "__main__":
    main()
