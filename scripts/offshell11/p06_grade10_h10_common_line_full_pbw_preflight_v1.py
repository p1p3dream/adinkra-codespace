#!/usr/bin/env python3
"""Source-guided full-PBW h10 output preflight on the common jet-kernel line."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-full-pbw-preflight-v1.json"
ACTIVE = ((0, 10), (8, 8), (9, 8), (24, 6), (33, 4), (36, 2))
INPUTS = (0, 1, 2, 3, 4, 2452, 27031, 59537, 40673, 32768, 32769, 32770)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def payload_hash(records):
    digest = hashlib.sha256()
    for mask, value in sorted(records.items()):
        digest.update(struct.pack("<Iq", mask, value))
    return digest.hexdigest()


def full_pbw(after, pbw, inverse):
    states, starts, sizes, offsets, matrix = pbw
    result = defaultdict(int)
    for state, value in after.items():
        index = inverse[state]
        for j in range(sizes[index]):
            target_index = starts[index] + j
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if target_index == index else 0)
            if factor:
                result[states[target_index]] += value * factor
    return {state: value for state, value in result.items() if value}


def main():
    assert not OUT.exists()
    manifest, line = [json.loads(p.read_text()) for p in (MANIFEST, LINE)]
    assert manifest["passed"] and line["passed"]
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    identity = np.eye(32, dtype=np.int64)
    def local(matrix):
        return [(int(matrix[i, i]), int(matrix[i, 16 + i]),
                 int(matrix[16 + i, i]), int(matrix[16 + i, 16 + i]))
                for i in range(16)]
    inverse_local, forward_local = local(identity - c), local(identity + c)
    prepared = {}
    sources = []
    for index, n in ACTIVE:
        item = manifest["ordered_columns"][index]
        formal = formal_source(item)
        split = transform(formal, inverse_local, n)
        unit_numerator = transform(split, forward_local)
        divisor = 1 << (item["formal_degree"] // 2 + 1)
        assert all(value % divisor == 0 for value in unit_numerator.values())
        unit = {mask: value // divisor for mask, value in unit_numerator.items() if value}
        prepared[index] = fock.terms(sorted(unit.items()))
        sources.append({"source_index": index, "radical_degree": n,
                        "formal_support": len(formal), "split_numerator_support": len(split),
                        "unit_support": len(unit), "unit_sha256": payload_hash(unit)})
        print("source", index, len(formal), len(split), len(unit), flush=True)
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    branches = {}
    for sign in ("plus", "minus"):
        weights = line["branches"][sign]["primitive_full38_source_line"]
        inputs = []
        for inp in INPUTS:
            q = right_q.right_charge_input(inp)
            after = defaultdict(int)
            for state, qcoef in q.items():
                for index, _ in ACTIVE:
                    if not weights[index]:
                        continue
                    for output, value in fock.source_action(state, prepared[index]).items():
                        after[output] += weights[index] * qcoef * value
            after = {state: value for state, value in after.items() if value}
            full = full_pbw(after, pbw, inverse)
            inputs.append({"input": inp, "right_q": sorted(q.items()),
                           "after_t_support": len(after), "full_fhat_support": len(full),
                           "full_fhat_outputs": sorted(full.items()) if len(full) <= 128 else
                           sorted(full.items(), key=lambda x: -abs(x[1]))[:128],
                           "full_fhat_output_list_truncated": len(full) > 128,
                           "output_charge_set": sorted({fock.charge(state) for state in full})})
            print(sign, inp, len(after), len(full), flush=True)
        branches[sign] = inputs
    result = {"schema": "p06-grade10-h10-common-line-full-pbw-preflight-v1",
              "passed": True, "source_unit_payloads": sources, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, LINE, GAMMA, fock.PBW)},
              "scope": "Twelve bounded literal input probes of the exact full unfiltered Fhat·T·right-Q h10 target on the common h12/h14 source-jet kernel line. Unit source transforms use inverse spin rotor, fixed radial filter, forward spin rotor and corrected degree normalization. This is not an all-input target identity, complete ambient h9 correction quotient, or selector-survival claim."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
