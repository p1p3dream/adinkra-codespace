#!/usr/bin/env python3
"""Independent local-pair exterior rotor and literal Fhat dual for q2 h8."""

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
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_selector_exterior_block_rotor import transform


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-q2-two-extra-dual-independent-audit-v1.json"
ROWS = ((5864, 10390), (5864, 27070))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def words(source, target, degree):
    diff = source ^ target
    changed = diff.bit_count()
    if changed > degree or (degree - changed) & 1:
        return
    required = 0
    equal = []
    for bit in range(16):
        if diff & (1 << bit):
            required |= 1 << (bit if source & (1 << bit) else 31 - bit)
        else:
            equal.append(bit)
    for pair in itertools.combinations(equal, (degree - changed) // 2):
        mask = required
        for bit in pair:
            mask |= (1 << bit) | (1 << (31 - bit))
        yield mask


def main():
    producer_path = P06 / "actual-image-curvature-fourform-grade10-h8-q2-two-additional-row-dual-target-v1.json"
    source_path = P06 / "actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json"
    formal_path = P06 / "actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json"
    producer = json.loads(producer_path.read_text())
    source = json.loads(source_path.read_text())
    formal_manifest = json.loads(formal_path.read_text())
    assert producer["passed"] and source["passed"] and formal_manifest["passed"]
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in (producer_path, source_path, formal_path, fock.PBW, fock.GAMMA)}
    formal_sources = {}
    saved_formal = {item["name"]: item for item in formal_manifest["entries"]}
    for item in source["entries"]:
        path = ROOT / item["payload"]
        assert sha(path) == item["payload_sha256"]
        bindings[str(path.relative_to(ROOT))] = sha(path)
        positive = reconstruct(read(path, b"P06PSGH1"), 14, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, 14)
        assert formal and len(formal) == saved_formal[item["name"]]["support"]
        formal_file = ROOT / saved_formal[item["name"]]["payload"]
        assert formal == read(formal_file, b"P06F14I1")
        bindings[str(formal_file.relative_to(ROOT))] = sha(formal_file)
        formal_sources[item["name"]] = formal
        print("formal", item["name"], len(formal), flush=True)

    gamma = np.frombuffer(fock.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(forward @ inverse, 2 * np.eye(32, dtype=np.int64))

    states, starts, sizes, offsets, matrix = fock.load_pbw()
    reverse = {out: [] for _, out in ROWS}
    for i, state in enumerate(states):
        for j in range(sizes[i]):
            index = starts[i] + j
            out = states[index]
            if out not in reverse:
                continue
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if index == i else 0)
            if factor:
                reverse[out].append((state, factor))
    result = []
    for input_state, output_state in ROWS:
        right = right_q.right_charge_input(input_state)
        unit = defaultdict(int)
        for right_state, right_factor in right.items():
            for middle, left_factor in reverse[output_state]:
                for word in words(right_state, middle, 18):
                    value = fock.source_action(right_state, fock.terms([(word, 1)])).get(middle, 0)
                    if value:
                        unit[word] += right_factor * left_factor * value
        unit = {mask: value for mask, value in unit.items() if value}
        assert len(unit) == next(row for row in producer["rows"] if row["input"] == input_state and row["output"] == output_state)["unit_dual_support"]
        split = transform(unit, forward.T)
        split = {mask: value for mask, value in split.items() if (mask & 65535).bit_count() == 8}
        formal_dual = transform(split, inverse.T)
        saved = next(row for row in producer["rows"] if row["input"] == input_state and row["output"] == output_state)
        assert len(split) == saved["split_dual_support"]
        assert len(formal_dual) == saved["formal_dual_support"]
        # Match the saved dual bytes, but these dictionaries were generated by
        # the separate local-pair recurrence rather than the producer runner.
        # The producer reused input-indexed paths for both outputs, so the
        # saved files contain only the second output. Both rows are computed
        # independently here; bind saved bytes only where they are immutable.
        if output_state == 27070:
            for kind, data in (("unit", unit), ("split", split), ("formal", formal_dual)):
                path = P06 / f"actual-image-curvature-fourform-grade10-h8-q2-dual-{input_state}-{kind}.bin"
                assert data == read(path, b"P06F14I1" if kind == "unit" else b"P06F14O1")
                bindings[str(path.relative_to(ROOT))] = sha(path)
        values = {}
        for name, formal in formal_sources.items():
            numerator = sum(value * formal_dual.get(mask, 0) for mask, value in formal.items())
            assert numerator % 1024 == 0
            values[name] = numerator // 1024
        assert values == saved["source_values"]
        result.append({"input": input_state, "output": output_state, "unit_support": len(unit), "split_support": len(split), "formal_dual_support": len(formal_dual), "source_values": values})
        print("row", input_state, output_state, values, flush=True)

    report = {
        "schema": "p06-grade10-h8-q2-two-extra-dual-independent-audit-v1",
        "passed": True,
        "scope": "All-mask reconstruction of three primitive q2 theta14 formal sources, independent literal right-Q and full PBW Fhat unit dual, Python local-pair transpose-forward N8 projection and inverse-transpose rotor, exact three-row contraction divided by 1024. Ambient correction and selector dimension separate.",
        "rows": result,
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
