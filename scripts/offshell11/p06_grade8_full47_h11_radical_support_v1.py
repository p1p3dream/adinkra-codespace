#!/usr/bin/env python3
"""Exact actual radical-eleven support census for the 47 grade-eight sources."""

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-full47-h11-radical-support-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and len(manifest["entries"]) == 47
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    signs = [-int(h[16 + i, i]) for i in range(16)]
    rows = []
    for index, item in enumerate(manifest["entries"]):
        if item["formal_degree"] < 11:
            nonzero = 0
            support = 0
        else:
            source = formal_source(dict(item, theta_degree=item["theta"]))
            assert source and all(mask.bit_count() == item["formal_degree"] for mask in source)
            support = len(source)
            report, _ = selected_radical(source, 11, signs)
            nonzero = report["nonzero"]
        rows.append({"source_index": index,
                     "formal_degree": item["formal_degree"],
                     "formal_support": support,
                     "h11_nonzero_support": nonzero})
        print(index, nonzero, flush=True)
    active = [row["source_index"] for row in rows if row["h11_nonzero_support"]]
    result = {
        "schema": "p06-grade8-full47-h11-radical-support-v1",
        "passed": True,
        "source_channels": 47,
        "h11_active_source_channels": len(active),
        "h11_active_source_indices": active,
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, GAMMA, Path(__file__))},
        "scope": "Exact pair-factorized actual radical-eleven support, source side only. It does not evaluate Fhat target outputs, ambient corrections, selector ranks or irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(active), flush=True)


if __name__ == "__main__":
    main()
