#!/usr/bin/env python3
"""Pair-factorized independent replay of ten candidate grade-eight h7 split jets."""

import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np

from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade16_aux_hook_independent_audit import parse, reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-filtered-jets-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-filtered-jets-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, producer = [json.loads(p.read_text()) for p in (MANIFEST, PRODUCER)]
    assert manifest["passed"] and producer["passed"]
    assert producer["source_indices"] == [2, 3, 4, 5, 22, 23, 24, 25, 37, 38]
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    h, inverse = np.eye(32, dtype=np.int64) + c, np.eye(32, dtype=np.int64) - c
    assert np.array_equal(h @ inverse, 2 * np.eye(32, dtype=np.int64))
    signs = [int(h[16 + i, i]) for i in range(16)]
    assert all(abs(value) == 1 for value in signs)
    rows = []
    for produced in producer["rows"]:
        index = produced["source_index"]
        source = manifest["entries"][index]
        source_path = ROOT / source["payload"]
        assert sha(source_path) == source["payload_sha256"]
        positive = reconstruct(parse(source_path, b"P06PSGH1"), source["theta"], -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, source["theta"])
        assert len(formal) == produced["formal_support"]
        meta, numerator = selected_radical(formal, 7, [-z for z in signs], materialize=True)
        assert numerator and all(value % 2 == 0 for value in numerator.values())
        split = {mask: value // 2 for mask, value in numerator.items() if value}
        assert all((mask & 65535).bit_count() == 7 and
                   mask.bit_count() == source["formal_degree"] for mask in split)
        payload = ROOT / produced["payload"]
        raw = payload.read_bytes()
        assert raw[:8] == b"P06H8J07"
        count, = struct.unpack_from("<I", raw, 8)
        assert len(raw) == 12 + 12 * count
        archived = dict(struct.iter_unpack("<Iq", memoryview(raw)[12:]))
        assert archived == split and sha(payload) == produced["payload_sha256"]
        assert count == produced["split_support"]
        assert math.gcd(*split.values()) == produced["split_gcd"]
        assert list(min(split.items())) == produced["split_first_cell"]
        rows.append({"source_index": index, "formal_support": len(formal),
                     "split_support": len(split), "pair_groups": meta["groups"],
                     "payload_sha256": sha(payload)})
        print(index, len(formal), len(split), flush=True)
    result = {
        "schema": "p06-grade8-h7-partial10-filtered-jets-independent-v1",
        "passed": True,
        "rows": rows,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MANIFEST, PRODUCER, GAMMA, Path(__file__))},
        "scope": "Independent cyclic-source reconstruction and pair-factorized inverse-H N7 rotor for ten candidate h7 channels. This is deliberately partial. Exact byte-level split payload agreement; full target, h6 correction quotient, and selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
