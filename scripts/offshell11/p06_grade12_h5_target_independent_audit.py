#!/usr/bin/env python3
"""Independent sparse dual selected-row replay of grade12 h5 targets."""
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
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h5-seven-source-dual-target-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-target-independent-audit.json"
SELECTED = ((54817, 26898), (5864, 27070), (27031, 5739))
HOOK = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json"
COPIES = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json"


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
    inverse_rotor = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    hook = json.loads(HOOK.read_text())
    copies = json.loads(COPIES.read_text())
    formal_sources = {}
    positive = reconstruct(read(ROOT / hook["payload"], b"P06PSGH1"), 18, -1)
    for root in (2,1,0):
        positive = source_step(positive, root, False)
    formal_sources["q3-theta18-10010"] = formal_from_theta(positive, 18)
    for item in copies["entries"]:
        name = f"q3-theta18-20100-copy{item['copy']}"
        positive = read(ROOT / item["positive_D5"], b"P06G12L1")
        for root in (2,1,0):
            positive = source_step(positive, root, False)
        formal_sources[name] = formal_from_theta(positive, 18)
    sources = {}
    for item in jets["entries"]:
        path = ROOT / item["split_payload"]
        assert sha(path) == item["split_payload_sha256"]
        degree = item["formal_degree"]
        sources[item["name"]] = (degree, item["radical_degree"],
                                 read(path, item["payload_magic"].encode()))
        if degree == 14:
            expected = read(P06 / f"actual-image-curvature-fourform-grade12-{item['name']}-common-formal.bin",
                            b"P06F14I1")
            assert formal_sources[item["name"]] == expected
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
        for degree, radial in ((14, 5), (10, 3), (6, 1)):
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
            formal_dual = rotor_transform(dual, inverse_rotor.T) if degree == 14 else None
            for name, (source_degree, source_radial, source) in sources.items():
                if (source_degree, source_radial) != (degree, radial):
                    continue
                numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
                assert numerator % (1 << (degree // 2)) == 0
                values[name] = numerator // (1 << (degree // 2))
                if degree == 14:
                    direct = sum(value * formal_dual.get(mask, 0)
                                 for mask, value in formal_sources[name].items())
                    assert direct % 256 == 0
                    assert direct // 256 == values[name]
        primary_row = next(row for row in primary["rows"]
                           if row["input"] == inp and row["output"] == out)
        assert values == primary_row["source_values"]
        results.append({"input_output": [inp, out], "reverse_Fhat": reverse[out],
                        "source_values": values})
        print(inp, out, values, flush=True)
    report = {"schema": "p06-grade12-h5-target-independent-audit-v1", "passed": True,
              "rows": results,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (JETS, PRIMARY, HOOK, COPIES, fock.PBW)},
              "scope": "Independent three selected raw h5 target rows by PBW reverse Fhat, graded right-Q and Python dual exterior rotor. The four q3 contributions are also contracted directly against positive-D5-derived formal sources through the inverse-transpose rotor, bypassing saved split payload bytes; q5/q7 s-dressed payloads use independently audited grade16 split blocks. No N4/sN2/s²N0 correction or selector dimension inference."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
