#!/usr/bin/env python3
"""All-plane covariance audit of the FK active (44+84)-to-128 derivative."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as physical_even
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE44 = BASE / "coupled_vector_320_active_derivative_44_to_128_v1.json"
ACTIVE84 = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_even_128_covariance_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    payload44 = json.loads(ACTIVE44.read_text())
    payload84 = json.loads(ACTIVE84.read_text())
    assert payload44["passed"] and payload84["passed"] and FK.read_bytes()[:8] == b"FK256J01"
    raw = np.frombuffer(FK.read_bytes(), dtype="<i8", count=2048,
                        offset=176).reshape(32, 32, 2)
    rotor = raw[..., 0] + 1j * raw[..., 1]
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    assert np.array_equal(rotor @ inverse2, 2 * np.eye(32))
    active = np.zeros((16, 128, 128), dtype=np.complex128)
    for offset, payload in ((0, payload44), (44, payload84)):
        for a, source, target, real, imag in payload["entries"]:
            active[a, offset + source, target] += complex(real, imag)
    derivative = np.einsum("jb,jir->bir", inverse2[16:, :], active)
    assert np.count_nonzero(derivative) == 11904
    gamma = np.array(struct.unpack_from("<11264b", physical.PHYS.read_bytes(),
                                        16392)).reshape(11, 32, 32)
    hspin = gamma[2:, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", physical.REPS.read_bytes(),
                                       2120)).reshape(583, 256)
    reverse128 = np.array([reps[231 + (j + 2) * 32 + a + 16, 128:256]
                           for j in range(9) for a in range(16)])
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: i for i, t in enumerate(triples)}
    pairs = list(itertools.combinations(range(9), 2))
    h44_basis = physical_even.physical44()
    failures = []
    mutation_detected = False
    mutation = derivative.copy()
    mutation[tuple(np.argwhere(mutation != 0)[0])] += 1
    for i in range(9):
        for j in range(i + 1, 9):
            v = np.zeros((9, 9), dtype=np.int64)
            v[i, j], v[j, i] = 2, -2
            h44 = np.zeros((44, 44), dtype=np.int64)
            for col, tensor in enumerate(h44_basis):
                t = np.zeros((9, 9), dtype=np.int64)
                for (a, b), value in tensor.items():
                    t[a, b] = value
                transformed = v @ t + t @ v.T
                for row in range(8):
                    h44[row, col] = transformed[row, row]
                for row, (a, b) in enumerate(pairs, start=8):
                    h44[row, col] = transformed[a, b]
            h84 = np.zeros((84, 84), dtype=np.int64)
            for col, triple in enumerate(triples):
                for pos, old in enumerate(triple):
                    for new in range(9):
                        if not v[new, old]:
                            continue
                        changed = triple[:pos] + (new,) + triple[pos + 1:]
                        if len(set(changed)) == 3:
                            parity = sum(changed[a] > changed[b]
                                         for a in range(3) for b in range(a + 1, 3))
                            h84[triple_index[tuple(sorted(changed))], col] += (
                                (-1) ** parity * v[new, old])
            h_even = np.zeros((128, 128), dtype=np.int64)
            h_even[:44, :44], h_even[44:, 44:] = h44, h84
            h128 = (np.kron(v, np.eye(16, dtype=np.int64))
                    + np.kron(np.eye(9, dtype=np.int64),
                              hspin[i] @ hspin[j]))[:128] @ reverse128
            rotation = gamma[2 + i] @ gamma[2 + j]
            residual = (np.einsum("ar,pir->pia", h128, derivative)
                        - np.einsum("pjr,ji->pir", derivative, h_even)
                        + np.einsum("pq,qir->pir", rotation, derivative))
            if np.any(residual):
                failures.append([i, j, int(np.count_nonzero(residual))])
            if i == 0 and j == 1:
                changed = (np.einsum("ar,pir->pia", h128, mutation)
                           - np.einsum("pjr,ji->pir", mutation, h_even)
                           + np.einsum("pq,qir->pir", rotation, mutation))
                mutation_detected = bool(np.any(changed))
    assert not failures and mutation_detected
    report = {
        "schema": "coupled-vector-320-fk-even-128-covariance-v1",
        "passed": True,
        "physical_even_to_128_derivative_nonzero": int(np.count_nonzero(derivative)),
        "transverse_spin9_rotations_checked": 36,
        "rotation_covariance_failures": failures,
        "single_coefficient_mutation_detected": mutation_detected,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ACTIVE44, ACTIVE84, FK, physical.PHYS, physical.REPS,
                          Path(physical_even.__file__), Path(__file__))},
        "boundary": "All 36 Spin9 rotations close exactly on the FK physical (44+84)-to-128 active derivative. This validates the degree-one active-factor frame, not the full regular-DVR block, its higher radical-degree couplings, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "rotations": 36, "failures": failures}))


if __name__ == "__main__":
    main()
