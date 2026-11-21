#!/usr/bin/env python3
"""Export the two h=3 type768 N2 highest seeds to typed physical128 Fock labels."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as abstract


ROOT = Path(__file__).resolve().parents[2]
HIGHEST = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
HIGHEST_SHA = "89103a2209836ee1b3f7f0318e1ec315a5d979543e63ad54da93e953aab30d77"
PHYS = ROOT / "results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin"
PHYS_SHA = "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
JOIN_SHA = "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780"
REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
REPS_SHA = "b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-physical-source.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(z):
    assert z.real == int(z.real) and z.imag == int(z.imag)
    return int(z.real), int(z.imag)


def vector_numerators(index):
    label = abstract.V[index]
    if label == 0:
        return [(8, -2)]
    slot = abs(label) - 1
    return [(2 * slot, -1), (2 * slot + 1, -1j if label > 0 else 1j)]


def main():
    for path, digest in ((HIGHEST, HIGHEST_SHA), (PHYS, PHYS_SHA),
                         (JOIN, JOIN_SHA), (REPS, REPS_SHA)):
        assert sha(path) == digest, path
    receipt = json.loads(HIGHEST.read_text())
    phases = receipt["abstract_spinor_phase_from_physical"]
    gamma = np.array(abstract.read_gamma(), dtype=np.int64)
    raw_s = np.array(struct.unpack_from("<2048i", PHYS.read_bytes(), 8),
                     dtype=np.int64).reshape(32, 32, 2)
    s = (gamma[1] - gamma[6]) @ (raw_s[:, :, 0] + 1j * raw_s[:, :, 1])
    rflat = np.array(struct.unpack_from("<2048q", JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    assert np.array_equal(s @ inverse, 2 * np.eye(32))
    assert np.count_nonzero(inverse[:16, :16]) == 0
    assert np.count_nonzero(inverse[16:, 16:]) == 0
    physical_gamma = np.array(struct.unpack_from("<11264b", PHYS.read_bytes(), 16392),
                              dtype=np.int64).reshape(11, 32, 32)
    hp = physical_gamma[2:11, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    output = []
    for seed in receipt["physical128_tensor_lambda2_highest_basis"]:
        source = defaultdict(complex)
        for v, a, b, c, coefficient in seed:
            for j, vector_numerator in vector_numerators(v):
                for beta in range(16):
                    spinor_numerator = inverse[16 + beta, a]
                    value = coefficient * phases[a] * vector_numerator * spinor_numerator
                    if value:
                        source[(j, beta, b, c)] += value * phases[b] * phases[c]
        source = {key: value for key, value in source.items() if value}
        assert source
        pairs = sorted({(b, c) for _, _, b, c in source})
        trace_checks = 0
        reconstruction_checks = 0
        for b, c in pairs:
            for alpha in range(16):
                total = sum(hp[j, alpha, beta] * source.get((j, beta, b, c), 0)
                            for j in range(9) for beta in range(16))
                assert total == 0
                trace_checks += 1
            for j in range(9):
                for beta in range(16):
                    expected = sum(
                        reps[231 + (j + 2) * 32 + (beta + 16), 128 + k]
                        * source.get((k // 16, k % 16, b, c), 0)
                        for k in range(128)
                    )
                    assert expected == source.get((j, beta, b, c), 0)
                    reconstruction_checks += 1
        records = [[j * 16 + beta, b, c, *gaussian(value)]
                   for (j, beta, b, c), value in sorted(source.items()) if j < 8]
        output.append({
            "records": records,
            "support": len(records),
            "full_vector_spinor_support": len(source),
            "gamma_trace_checks": trace_checks,
            "physical128_reconstruction_checks": reconstruction_checks,
        })
    payload = {
        "schema": "p06-grade24-h3-type768-physical-source-v1",
        "highest_sha256": HIGHEST_SHA,
        "physical_gamma_sha256": PHYS_SHA,
        "spinor_join_sha256": JOIN_SHA,
        "physical_representatives_sha256": REPS_SHA,
        "normalization": "4 times abstract highest seed; physical128 free j=0..7, beta=0..15; canonical Fock radical pair b<c",
        "sources": output,
        "scope": "Two typed source Clebsch vectors only. No C_sigma membership, F(1) image, correction rank, or selector result.",
    }
    OUT.write_text(json.dumps(payload, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
