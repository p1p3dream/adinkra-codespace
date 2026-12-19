#!/usr/bin/env python3
"""Full-charge input-zero target preflight for ten candidate grade-eight h7 jets."""

import hashlib
import json
import math
import struct
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JETS = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-filtered-jets-v1.json"
JET_AUDIT = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-filtered-jets-independent-v1.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    jets, audit, manifest = [json.loads(path.read_text())
                             for path in (JETS, JET_AUDIT, MANIFEST)]
    assert jets["passed"] and audit["passed"] and manifest["passed"]
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]),
              int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    pbw = fock.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    rows = []
    for jet in jets["rows"]:
        index = jet["source_index"]
        source = manifest["entries"][index]
        path = ROOT / jet["payload"]
        assert sha(path) == jet["payload_sha256"]
        raw = path.read_bytes()
        assert raw[:8] == b"P06H8J07"
        count, = struct.unpack_from("<I", raw, 8)
        assert len(raw) == 12 + 12 * count
        split = dict(struct.iter_unpack("<Iq", memoryview(raw)[12:]))
        assert count == jet["split_support"]
        unit = transform(split, local)
        assert unit and all(mask.bit_count() == source["formal_degree"] for mask in unit)
        assert all(-(1 << 63) <= value < 1 << 63 for value in unit.values())
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for state, factor in right.items():
            for output, value in fock.source_action(state, prepared).items():
                after[output] += factor * value
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse_pbw)
        denominator = 1 << (source["formal_degree"] // 2)
        charges = Counter(abs(fock.charge(state)) for state in full)
        rows.append({
            "source_index": index,
            "unit_numerator_support": len(unit),
            "unit_numerator_gcd": math.gcd(*unit.values()),
            "after_t_support": len(after),
            "full_output_support": len(full),
            "full_output_numerator_sha256": output_hash(full),
            "full_output_numerator_gcd": math.gcd(*full.values()) if full else 0,
            "denominator": denominator,
            "absolute_charge_histogram": {str(k): v for k, v in sorted(charges.items())},
            "full_output_numerator": [[state, value] for state, value in sorted(full.items())],
        })
        print(index, len(unit), len(full), flush=True)
    report = {
        "schema": "p06-grade8-h7-partial10-input0-outputs-v1",
        "passed": True,
        "literal_input": 0,
        "right_q": {str(k): value for k, value in right.items()},
        "source_indices": jets["source_indices"],
        "rows": rows,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (JETS, JET_AUDIT, MANIFEST, GAMMA, fock.PBW, Path(__file__))},
        "scope": "Deliberately partial ten-channel source-only all-charge full-output h7 input-zero preflight. Full h6 ambient correction quotient, C_sigma projection and selector are not tested.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
