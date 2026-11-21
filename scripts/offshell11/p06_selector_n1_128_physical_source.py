#!/usr/bin/env python3
"""Export eight N1 physical128 tensor radical16 highest seeds."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_type768_physical_source as adapter

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-selector-n1-128-abstract-highest.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-128-physical-source.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and len(highest["entries"]) == 8
    for path, digest in ((adapter.PHYS, adapter.PHYS_SHA),
                         (adapter.JOIN, adapter.JOIN_SHA),
                         (adapter.REPS, adapter.REPS_SHA)):
        assert sha(path) == digest
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    gamma = np.array(abstract.read_gamma(), dtype=np.int64)
    raw_s = np.array(struct.unpack_from("<2048i", adapter.PHYS.read_bytes(), 8),
                     dtype=np.int64).reshape(32, 32, 2)
    s = (gamma[1] - gamma[6]) @ (raw_s[:, :, 0] + 1j * raw_s[:, :, 1])
    rflat = np.array(struct.unpack_from("<2048q", adapter.JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    assert np.array_equal(s @ inverse, 2 * np.eye(32))
    assert np.count_nonzero(inverse[:16, :16]) == 0
    assert np.count_nonzero(inverse[16:, 16:]) == 0
    physical_gamma = np.array(struct.unpack_from("<11264b", adapter.PHYS.read_bytes(), 16392),
                              dtype=np.int64).reshape(11, 32, 32)
    hp = physical_gamma[2:11, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", adapter.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    output = []
    for entry in highest["entries"]:
        source = defaultdict(complex)
        for vector, physical_spinor, radical_spinor, coefficient in entry["seed"]:
            for j, vector_numerator in adapter.vector_numerators(vector):
                for beta in range(16):
                    spinor_numerator = inverse[16 + beta, physical_spinor]
                    value = (coefficient * phases[physical_spinor] * vector_numerator
                             * spinor_numerator * phases[radical_spinor])
                    if value:
                        source[(j, beta, radical_spinor)] += value
        source = {key: value for key, value in source.items() if value}
        assert source
        radial_labels = sorted({radial for _, _, radial in source})
        trace_checks = reconstruction_checks = 0
        for radical in radial_labels:
            for alpha in range(16):
                assert sum(hp[j, alpha, beta] * source.get((j, beta, radical), 0)
                           for j in range(9) for beta in range(16)) == 0
                trace_checks += 1
            for j in range(9):
                for beta in range(16):
                    expected = sum(
                        reps[231 + (j + 2) * 32 + (beta + 16), 128 + k]
                        * source.get((k // 16, k % 16, radical), 0)
                        for k in range(128))
                    assert expected == source.get((j, beta, radical), 0)
                    reconstruction_checks += 1
        records = [[j * 16 + beta, radical, *adapter.gaussian(value)]
                   for (j, beta, radical), value in sorted(source.items()) if j < 8]
        assert records
        output.append({"doubled_highest": entry["doubled_highest"],
                       "abstract_seed_support": entry["highest_support"],
                       "physical_free_records": records,
                       "physical_free_support": len(records),
                       "full_physical_vector_spinor_support": len(source),
                       "gamma_trace_checks": trace_checks,
                       "physical_reconstruction_checks": reconstruction_checks})
    receipt = {
        "schema": "p06-selector-n1-128-physical-source-v1",
        "passed": True,
        "normalization": "4 times abstract highest seeds, physical128 free j=0..7 beta=0..15, radical Chevalley phase as in archived highest adapter",
        "sources": output,
        "scope": "Eight exact typed physical gamma-traceless 128 tensor radical16 source seeds only. No C_sigma membership, Fhat image, right spectator, or selector claim.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (HIGHEST, PHASE, adapter.PHYS, adapter.JOIN,
                                      adapter.REPS, Path(adapter.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [item["physical_free_support"] for item in output])


if __name__ == "__main__":
    main()
