#!/usr/bin/env python3
"""Exact pre-Euler Spin(10) forward Clebsch coefficients on the archived e0 fibre."""
import argparse
from collections import Counter
from hashlib import file_digest
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def build(root):
    p00 = root / "docs/11d-offshell-work/P00"
    p05 = root / "docs/11d-offshell-work/P05"
    characters = p05 / "p05_full32_rest_character-20261202.json"
    layouts = json.loads((p00 / "legacy-layouts.json").read_text())["formats"]
    paths = {}
    hashes = {}
    for key in ("H1760MJ1", "QGAUGEP1"):
        layout = layouts[key]
        paths[key] = root / layout["path"]
        hashes[key] = sha(paths[key])
        assert hashes[key] == layout["sha256"]
    hashes["rest_character"] = sha(characters)
    chars = json.loads(characters.read_text())

    D, S, F, B = 11, 32, 352, 231
    with paths["QGAUGEP1"].open("rb") as stream:
        assert stream.read(8) == b"QGAUGEP1"
        stats = struct.unpack("<4IQ", stream.read(24))
        assert stats[0] == 0
        offset = stream.tell() + S * F * B * 4
    assert offset == layouts["QGAUGEP1"]["arrays"][1]["offset"]
    fb6 = np.memmap(paths["QGAUGEP1"], dtype="<i4", mode="r",
                    offset=offset, shape=(S, F, B))

    with paths["H1760MJ1"].open("rb") as stream:
        assert stream.read(8) == b"H1760MJ1"
    g = np.fromfile(paths["H1760MJ1"], dtype="i1", offset=8 + 2*S*S*8,
                    count=(D+1)*S*S).astype(np.int64).reshape(D+1, S, S)
    J, gamma, C = g[0], g[1:D], g[D]
    ident = np.eye(S, dtype=np.int64)
    assert np.array_equal(C, -J)
    volume = ident.copy()
    for v in gamma:
        volume = volume @ v
    assert np.array_equal(volume, J)
    for i in range(D):
        assert np.array_equal(g[i].T, (-1 if i == 0 else 1)*g[i])
        for j in range(i, D):
            assert np.array_equal(g[i]@g[j] + g[j]@g[i],
                                  2*(1 if i else -1)*int(i == j)*ident)
    # The commutator of g_i*g_j/2 with g_k is the vector generator.
    for i, j in combinations(range(1, D), 2):
        spin = g[i] @ g[j]
        for k in range(D):
            expected = 2*(int(k == j)*g[i] - int(k == i)*g[j])
            assert np.array_equal(spin @ g[k] - g[k] @ spin, expected)

    def trace(psi):
        return sum(v @ p for v, p in zip(gamma, psi))

    def embedding(s):
        return gamma @ s

    def word(indices):
        result = ident
        for i in indices:
            result = result @ g[i]
        return result

    # Channel tensors times 60, so no division or complex arithmetic.
    # Each coefficient matrix is [spinor component out, charge in].
    parity = {"trace": -1, "traceless_metric": -1,
              "three_form_trace": 1, "three_form_traceless": 1}
    nonzero = Counter()
    matched = Counter()
    coords = list(combinations_with_replacement(range(D), 2))
    coords += list(combinations(range(D), 3))
    for col, indices in enumerate(coords):
        # Transpose the two spin indices only to convert storage to action.
        actual = fb6[:, S:, col].reshape(S, 10, S).transpose(1, 2, 0)
        if 0 in indices:
            # Every time-index boson coordinate is an actual gauge direction.
            assert not actual.any(), indices
            matched["pure_gauge_input"] += actual.size
            continue
        parts = {}
        if len(indices) == 2:
            i, j = indices
            h = np.zeros((10, 10), dtype=np.int64)
            h[i-1, j-1] = h[j-1, i-1] = 1
            tr = int(np.trace(h))
            parts["trace"] = 3 * tr * embedding(J)
            parts["traceless_metric"] = -3 * J @ np.einsum(
                "ij,jab->iab", 10*h - tr*np.eye(10, dtype=np.int64), gamma)
            assert np.array_equal(trace(parts["trace"]), 30*tr*J)
            assert not trace(parts["traceless_metric"]).any()
            matched["metric_input"] += actual.size
        else:
            slash = word(indices)
            igr = np.zeros((10, S, S), dtype=np.int64)
            for position, i in enumerate(indices):
                igr[i-1] = (-1)**position * word(indices[:position]+indices[position+1:])
            trace_output = embedding(J @ slash)
            parts["three_form_trace"] = trace_output
            parts["three_form_traceless"] = 30 * (J @ igr) + 9 * trace_output
            assert np.array_equal(trace(trace_output), 10*J@slash)
            assert not trace(parts["three_form_traceless"]).any()
            matched["three_form_input"] += actual.size
        assert np.array_equal(sum(parts.values()), 10 * actual), indices
        for name, part in parts.items():
            assert np.array_equal(J @ part, parity[name] * (part @ J))
            nonzero[name] += int(part.any())
    assert [nonzero[k] for k in parity] == [10, 55, 120, 120]

    channels = []
    for c in (1, -1):
        channels.extend([
            dict(source="trace", charge_chirality=c, target=f"spinor_{c}",
                 channel="E(J q) * (tr h/10)", coefficient="1/2"),
            dict(source="traceless_metric", charge_chirality=c,
                 target=f"gamma_traceless_vector_spinor_{-c}",
                 channel="J h0_ij gamma_j q", coefficient="-1/2"),
            dict(source="three_form", charge_chirality=c, target=f"spinor_{-c}",
                 channel="E(J slash(A) q)", coefficient="1/60"),
            dict(source="three_form", charge_chirality=c,
                 target=f"gamma_traceless_vector_spinor_{c}",
                 channel="J contraction_i(A) q + (3/10) E(J slash(A) q)_i",
                 coefficient="1/2"),
        ])
    predicted = {(r["source"], r["charge_chirality"], r["target"]): r
                 for r in chars["ordinary_forward_channels"]}
    assert set(predicted) == {(r["source"], r["charge_chirality"], r["target"])
                              for r in channels}
    for r in channels:
        char = predicted[r["source"], r["charge_chirality"], r["target"]]
        assert char["count"] == 1
        r["degree_pairs_not_excluded"] = char["degree_pairs_not_excluded"]
    return {
        "schema": "p05-full32-rest-forward-v1",
        "scope": "Actual archived forward tensor at p=e0 modulo gauge, no Euler projection or fitted completion",
        "input_sha256": hashes,
        "source_dimensions": [55, 120],
        "target_dimensions": [32, 288],
        "matched_FB6_entries": dict(matched),
        "nonzero_real_basis_inputs_by_channel": dict(nonzero),
        "charge_basis": "Archived real columns; complex chirality c means J q = c i q.",
        "forward_scale": "FB6/6 at p=e0. At p=t e0 multiply by t.",
        "trace_convention": "E(s)_i=gamma_i s; gamma trace of E(s) is 10s. Coefficients into embedded trace, not contracted trace.",
        "channels": channels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    options = parser.parse_args()
    print(json.dumps(build(options.root), indent=2, sort_keys=True))
