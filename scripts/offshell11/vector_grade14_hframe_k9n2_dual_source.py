#!/usr/bin/env python3
"""Export the canonical radical-N2 Spin(9) vector in scalar14 H coordinates."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
BASE = ROOT / "results/direct_splitting_grade14_canonical_k9n2_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_grade14_hframe_k9n2_dual_20261031"
SHA = {
    "gamma": "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    "screen": "f2098e579ef966cfabdc9592e76394dda8b9d11b5176b434af44f14285038a68",
    "base": "36610ab65591c208ed983131f22aff42b9d92c39d1f2c5347a1f33768261356e",
}


def mul(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def main() -> None:
    for name, path in (("gamma", GAMMA), ("screen", SCREEN), ("base", BASE)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != SHA[name]:
            raise AssertionError(f"{name} drift")
    frame = json.loads(SCREEN.read_text())
    if frame["physical_axes"] != list(range(2, 11)):
        raise AssertionError("H screen axes drift")
    blob = GAMMA.read_bytes()
    flat = struct.unpack_from("<11264h", blob, 72)
    gamma = [[[flat[1024 * v + 32 * a + b] for b in range(32)] for a in range(32)]
             for v in range(11)]
    screen = [(0,)]
    for i in range(2, 6):
        screen.extend(((i, i + 5), (i, -(i + 5))))
    e = []
    for entry in screen:
        if len(entry) == 1:
            e.append(gamma[entry[0]])
        else:
            pos, signed = entry
            w, sign = abs(signed), 1 if signed > 0 else -1
            e.append([[gamma[pos][a][b] + sign * gamma[w][a][b] for b in range(32)]
                      for a in range(32)])
    charge = [[0] * 32 for _ in range(32)]
    for a in range(32):
        charge[a][31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    metric = mul(charge, gamma[6])
    h = [row[:16] for row in metric[:16]]
    if any(mul(h, h)[a][b] != int(a == b) for a in range(16) for b in range(16)):
        raise AssertionError("radical metric inverse")
    # E_H=(−z,−(v2+w2),+i(v2−w2),...): phases relative to
    # the real diagonal screen of the canonical-K9N2 receipt.
    phase = [(-1, 0), (-1, 0), (0, 1), (-1, 0), (0, 1),
             (-1, 0), (0, 1), (-1, 0), (0, 1)]
    if len(phase) != 9:
        raise AssertionError("screen phase count")
    pairs = list(itertools.combinations(range(9), 2))
    bivectors = {}
    for j, k in pairs:
        real_base = mul(h, [row[:16] for row in mul(e[j], e[k])[:16]])
        factor = (phase[j][0] * phase[k][0] - phase[j][1] * phase[k][1],
                  phase[j][0] * phase[k][1] + phase[j][1] * phase[k][0])
        if any(real_base[a][b] != -real_base[b][a] for a in range(16) for b in range(16)):
            raise AssertionError("radical bivector not skew")
        bivectors[(j, k)] = (real_base, factor)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: n for n, t in enumerate(triples)}
    source = []
    for i in range(9):
        column = {}
        for j, k in pairs:
            if i in (j, k):
                continue
            order = (i, j, k)
            sign = -1 if sum(order[a] > order[b] for a in range(3)
                             for b in range(a + 1, 3)) & 1 else 1
            t = triple_index[tuple(sorted(order))]
            real_base, factor = bivectors[(j, k)]
            for a in range(16):
                for b in range(a + 1, 16):
                    v = real_base[a][b]
                    if v:
                        key = (t, a, b)
                        if key in column:
                            raise AssertionError("duplicate source coordinate")
                        column[key] = (sign * factor[0] * v, sign * factor[1] * v)
        if len(column) != 224:
            raise AssertionError("H-frame canonical vector support")
        source.append([[t, a, b, re, im] for (t, a, b), (re, im) in sorted(column.items())])
    # The construction above follows the convenient diagonal-screen order
    # (z, four +/- pairs), whereas H1760 physical axes2..10 are the four
    # pairs first and z last.  Transport BOTH the vector column and each
    # 84 three-form basis index, including its exterior permutation sign.
    old_to_h = (8, 0, 1, 2, 3, 4, 5, 6, 7)
    remapped = []
    for column in source:
        transformed = []
        for t, a, b, re, im in column:
            moved = [old_to_h[x] for x in triples[t]]
            exterior_sign = -1 if sum(moved[x] > moved[y] for x in range(3)
                                      for y in range(x + 1, 3)) & 1 else 1
            transformed.append([triple_index[tuple(sorted(moved))], a, b,
                                exterior_sign * re, exterior_sign * im])
        remapped.append(sorted(transformed))
    source = remapped[1:] + remapped[:1]
    if any(max(abs(v) for row in source for item in row for v in item[3:]) > 2 for _ in (0,)):
        raise AssertionError("source coefficient bound")
    payload = {
        "schema": "direct-splitting-grade14-H-frame-K9N2-dual-source-v1",
        "passed": True,
        "source_basis": "physical H1760 transverse axes2..10, physical84 triples lexicographic, canonical D radical labels0..15",
        "definition": "X_i=sum_{j<k} e_i wedge e_j wedge e_k tensor [Hrad (Gamma_Hj Gamma_Hk)|rad], with no 1/2 factor",
        "spinor_phase_from_real_screen": [[re, im] for re, im in phase],
        "column_order": ["H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9", "H10"],
        "radical_degree": 2,
        "columns": source,
        "boundary": "A nonzero nine-vector source inside K9,N2, not corrected-j c_i. No L14 scalar matrix element or constrained-image conclusion.",
    }
    OUT.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode()
    (OUT / "source.json").write_bytes(data)
    report = {
        "schema": "direct-splitting-grade14-H-frame-K9N2-dual-source-receipt-v1",
        "passed": True,
        "input_sha256": SHA,
        "payload_sha256": hashlib.sha256(data).hexdigest(),
        "source_columns": 9,
        "coordinates_per_column": [len(x) for x in source],
        "maximum_abs_component": 2,
        "first_coordinate": source[0][0],
        "boundary": payload["boundary"],
    }
    (OUT / "receipt.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str((OUT / 'receipt.json').relative_to(ROOT))}))


if __name__ == "__main__":
    main()
