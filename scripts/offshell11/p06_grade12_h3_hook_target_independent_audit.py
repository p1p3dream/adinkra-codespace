#!/usr/bin/env python3
"""Independent sparse dual selected-row replay of grade12 h3 hook targets."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_selector_exterior_block_rotor import transform as rotor_transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade12-h3-hook-filtered-jets.json"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h3-six-source-dual-target-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json"
SELECTED = ((54817, 26898), (6169, 5739), (46241, 45673), (32389, 28566))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def possible_words(source, target, degree):
    diff = source ^ target
    changed = diff.bit_count()
    if changed > degree or (degree - changed) & 1:
        return
    base = 0
    equal = []
    for bit in range(16):
        if diff & (1 << bit):
            base |= 1 << (bit if source & (1 << bit) else 31 - bit)
        else:
            equal.append(bit)
    for modes in itertools.combinations(equal, (degree - changed) // 2):
        word = base
        for bit in modes:
            word |= (1 << bit) | (1 << (31 - bit))
        yield word


def main():
    jets, primary = [json.loads(p.read_text()) for p in (JETS, PRIMARY)]
    assert jets["passed"] and primary["passed"]
    gamma_blob = fock.GAMMA.read_bytes()
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    dual_rotor = forward.T
    sources = {}
    for item in jets["entries"]:
        path = ROOT / item["split_payload"]
        assert sha(path) == item["split_payload_sha256"]
        degree = item.get("formal_degree", 8)
        sources[item["name"]] = (degree, item["radical_degree"],
                                 read(path, b"P06H12J3" if degree == 12 else b"P06H16J1"))
    pbw = fock.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    outputs = {out for _, out in SELECTED}
    reverse = {out: [] for out in outputs}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            output_index = starts[index] + j
            out = states[output_index]
            if out not in outputs:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            coeff = raw // 256 + (660 if output_index == index else 0)
            if coeff:
                reverse[out].append((state, coeff))
    for row in reverse.values():
        row.sort()
    results = []
    for inp, out in SELECTED:
        right = right_q.right_charge_input(inp)
        values = {}
        for degree, radial in ((12, 3), (8, 1)):
            functional = defaultdict(int)
            for right_state, right_coeff in right.items():
                for intermediate, f_coeff in reverse[out]:
                    for word in possible_words(right_state, intermediate, degree):
                        coefficient = fock.source_action(
                            right_state, fock.terms([(word, 1)])).get(intermediate, 0)
                        if coefficient:
                            functional[word] += right_coeff * f_coeff * coefficient
            functional = {key: value for key, value in functional.items() if value}
            dual = rotor_transform(functional, dual_rotor)
            dual = {mask: value for mask, value in dual.items()
                    if (mask & 65535).bit_count() == radial}
            for name, (source_degree, source_radial, source) in sources.items():
                if (source_degree, source_radial) != (degree, radial):
                    continue
                numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
                assert numerator % (1 << (degree // 2)) == 0
                values[name] = numerator // (1 << (degree // 2))
        primary_row = next(row for row in primary["rows"]
                           if row["input"] == inp and row["output"] == out)
        assert values == primary_row["source_values"]
        results.append({"input_output": [inp, out], "reverse_Fhat": reverse[out],
                        "source_values": values})
        print(inp, out, values, flush=True)
    report = {"schema": "p06-grade12-h3-hook-target-independent-audit-v1", "passed": True,
              "rows": results,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (JETS, PRIMARY, fock.PBW)},
              "scope": "Independent four selected raw h3 target rows by PBW reverse Fhat, graded right-Q, direct unit Clifford monomial action, Python dual exterior rotor and split source pairing. No N2/sN0 correction or selector dimension inference."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
