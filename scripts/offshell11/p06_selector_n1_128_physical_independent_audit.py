#!/usr/bin/env python3
"""Independent typed 128 reconstruction and gamma-trace audit for N1 seeds."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_physical_source as source

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-selector-n1-128-physical-source.json"
ABSTRACT = P06 / "actual-image-selector-n1-128-abstract-highest.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = P06 / "actual-image-selector-n1-128-physical-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and len(producer["sources"]) == 8
    abstract = json.loads(ABSTRACT.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    inverse_flat = np.array(struct.unpack_from("<2048q", source.JOIN.read_bytes(), 8 + 168),
                            dtype=np.int64).reshape(32, 32, 2)
    inverse = inverse_flat[:, :, 0] + 1j * inverse_flat[:, :, 1]
    gamma = np.array(struct.unpack_from("<11264b", source.PHYS.read_bytes(), 16392),
                     dtype=np.int64).reshape(11, 32, 32)
    reps = np.array(struct.unpack_from("<149248i", source.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    # Use only the free 128 records and independently reconstruct the dependent
    # ninth vector component through the physical representative matrix.
    checks = []
    for entry, abstract_entry in zip(producer["sources"], abstract["entries"]):
        assert entry["doubled_highest"] == abstract_entry["doubled_highest"]
        rebuilt = defaultdict(complex)
        for vector, physical_spinor, radical_spinor, coefficient in abstract_entry["seed"]:
            for j, vector_coefficient in source.vector_numerators(vector):
                for beta in range(16):
                    value = (coefficient * phases[physical_spinor] * phases[radical_spinor]
                             * vector_coefficient * inverse[16 + beta, physical_spinor])
                    if value:
                        rebuilt[(16 * j + beta, radical_spinor)] += value
        rebuilt = {key: value for key, value in rebuilt.items() if value and key[0] < 128}
        saved = {(free, radical): complex(real, imag)
                 for free, radical, real, imag in entry["physical_free_records"]}
        assert rebuilt == saved
        by_radical = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
        for free, radical, real, imag in entry["physical_free_records"]:
            by_radical[radical][free] = complex(real, imag)
        assert by_radical
        reconstructed_cells = 0
        trace_cells = 0
        for radical, free in by_radical.items():
            full = np.empty((9, 16), dtype=np.complex128)
            for vector in range(9):
                for beta in range(16):
                    row = 231 + (vector + 2) * 32 + beta + 16
                    full[vector, beta] = reps[row, 128:256] @ free
                    reconstructed_cells += 1
                    if vector < 8:
                        assert full[vector, beta] == free[16 * vector + beta]
            for alpha in range(16):
                assert sum(gamma[vector + 2, alpha + 16, beta + 16]
                           * full[vector, beta]
                           for vector in range(9) for beta in range(16)) == 0
                trace_cells += 1
            mutated = full.copy()
            mutated[0, 0] += 1
            assert any(sum(gamma[vector + 2, alpha + 16, beta + 16]
                           * mutated[vector, beta]
                           for vector in range(9) for beta in range(16)) != 0
                       for alpha in range(16))
        assert reconstructed_cells == entry["physical_reconstruction_checks"]
        assert trace_cells == entry["gamma_trace_checks"]
        checks.append({"doubled_highest": entry["doubled_highest"],
                       "radical_labels": len(by_radical),
                       "free_records": len(entry["physical_free_records"]),
                       "physical_reconstruction_checks": reconstructed_cells,
                       "gamma_trace_checks": trace_cells,
                       "abstract_to_physical_free_records_verified": len(saved),
                       "trace_mutation_detected_each_radical": True})
    receipt = {
        "schema": "p06-selector-n1-128-physical-independent-audit-v1",
        "passed": True,
        "sources": checks,
        "scope": "All eight abstract highest seeds map exactly to the saved physical128 free records using the archived spinor phase, then reconstruct the 9x16 vector-spinor and have zero gamma trace. A one-cell trace mutation is detected for each radical slice. C_sigma membership, unit-Fock image, and selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, ABSTRACT, PHASE, source.PHYS,
                                      source.REPS, source.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
