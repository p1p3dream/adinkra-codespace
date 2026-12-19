#!/usr/bin/env python3
"""Physical free-coordinate lift of all ten N1 128 x 128 total768 lines."""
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
HIGHEST = BASE / "actual-image-selector-n1-128-right128-total768-highest.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-128-all10-total768-physical-source.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and len(highest["seeds"]) == 10
    for path, digest in ((adapter.PHYS, adapter.PHYS_SHA),
                         (adapter.JOIN, adapter.JOIN_SHA),
                         (adapter.REPS, adapter.REPS_SHA)):
        assert sha(path) == digest
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    gamma = np.array(abstract.read_gamma(), dtype=np.int64)
    raw_s = np.array(struct.unpack_from("<2048i", adapter.PHYS.read_bytes(), 8),
                     dtype=np.int64).reshape(32, 32, 2)
    s = (gamma[1] - gamma[6]) @ (raw_s[:, :, 0] + 1j * raw_s[:, :, 1])
    rflat = np.array(struct.unpack_from("<2048q", adapter.JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    assert np.array_equal(s @ inverse, 2 * np.eye(32))
    physical_gamma = np.array(struct.unpack_from("<11264b", adapter.PHYS.read_bytes(), 16392),
                              dtype=np.int64).reshape(11, 32, 32)
    hp = physical_gamma[2:11, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", adapter.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    reconstruction = np.array(
        [reps[231 + (j + 2) * 32 + (alpha + 16), 128:256]
         for j in range(9) for alpha in range(16)], dtype=np.int64)
    assert np.array_equal(reconstruction[:128], np.eye(128, dtype=np.int64))
    output = []
    for seed_index, seed in enumerate(highest["seeds"]):
        full = defaultdict(complex)
        for (v, a, radical, u, b), coefficient in seed:
            for j, left_vector in adapter.vector_numerators(v):
                for k, right_vector in adapter.vector_numerators(u):
                    for alpha in range(16):
                        left_spinor = inverse[16 + alpha, a]
                        if not left_spinor:
                            continue
                        for beta in range(16):
                            right_spinor = inverse[16 + beta, b]
                            if not right_spinor:
                                continue
                            full[(j, alpha, radical, k, beta)] += (
                                coefficient * phase[a] * phase[radical] * phase[b]
                                * left_vector * right_vector * left_spinor * right_spinor)
        full = {key: value for key, value in full.items() if value}
        assert full
        left_checks = right_checks = 0
        for radical in sorted({key[2] for key in full}):
            matrix_real = np.zeros((144, 144), dtype=np.int64)
            matrix_imag = np.zeros((144, 144), dtype=np.int64)
            for (j, alpha, r, k, beta), value in full.items():
                if r == radical:
                    integer = adapter.gaussian(value)
                    matrix_real[j * 16 + alpha, k * 16 + beta] = integer[0]
                    matrix_imag[j * 16 + alpha, k * 16 + beta] = integer[1]
            for matrix in (matrix_real, matrix_imag):
                assert np.array_equal(reconstruction @ matrix[:128, :], matrix)
                assert np.array_equal((reconstruction @ matrix[:, :128].T).T, matrix)
            for k in range(9):
                for beta in range(16):
                    for out in range(16):
                        value = sum(hp[j, out, alpha] * full.get((j, alpha, radical, k, beta), 0)
                                    for j in range(9) for alpha in range(16))
                        assert value == 0
                        left_checks += 1
            for j in range(9):
                for alpha in range(16):
                    for out in range(16):
                        value = sum(hp[k, out, beta] * full.get((j, alpha, radical, k, beta), 0)
                                    for k in range(9) for beta in range(16))
                        assert value == 0
                        right_checks += 1
        records = [[j * 16 + alpha, radical, 128 + k * 16 + beta,
                    *adapter.gaussian(value)]
                   for (j, alpha, radical, k, beta), value in sorted(full.items())
                   if j < 8 and k < 8]
        assert records
        output.append({"seed_index": seed_index,
                       "abstract_highest_support": len(seed),
                       "full_physical_support": len(full),
                       "free_record_count": len(records),
                       "left_gamma_trace_checks": left_checks,
                       "right_gamma_trace_checks": right_checks,
                       "both_144_by_128_physical_reconstructions_exact": True,
                       "free_records": records})
    receipt = {
        "schema": "p06-selector-n1-128-all10-total768-physical-source-v1",
        "passed": True,
        "normalization": "16 times abstract highest seed, using two independent archived physical spinor inverse blocks and two vector numerators; radical Chevalley phase included",
        "entries": output,
        "scope": "All ten exact typed physical128-left by radical16 by physical128-right total768 highest sources. Both physical gamma traces and representative reconstructions checked. Right Morita charge-dual contraction, O-integral C_sigma liftability and unit Fhat remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, PHASE, adapter.PHYS, adapter.JOIN, adapter.REPS)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [item["free_record_count"] for item in output])


if __name__ == "__main__":
    main()
