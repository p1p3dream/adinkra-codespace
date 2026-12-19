#!/usr/bin/env python3
"""Audit the FK active-charge frame against all transverse Spin9 rotations."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_derivative_frame_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(raw: np.ndarray) -> np.ndarray:
    return raw[..., 0].astype(np.complex128) + 1j * raw[..., 1]


def main() -> None:
    assert not OUT.exists()
    payload = json.loads(ACTIVE.read_text())
    assert payload["passed"] and FK.read_bytes()[:8] == b"FK256J01"
    blob = FK.read_bytes()
    rotor = gaussian(np.frombuffer(blob, dtype="<i8", count=2048, offset=176)
                     .reshape(32, 32, 2))
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    assert np.array_equal(rotor @ inverse2, 2 * np.eye(32))
    active = np.zeros((16, 84, 128), dtype=np.complex128)
    for a, source, target, real, imag in payload["entries"]:
        active[a, source, target] += complex(real, imag)
    derivative = np.einsum("ab,air->bir", inverse2[16:, :], active)
    assert np.count_nonzero(derivative) == 10752

    raw_s = np.array(struct.unpack_from("<2048i", physical.PHYS.read_bytes(), 8))
    raw_s = gaussian(raw_s.reshape(32, 32, 2))
    gamma = np.array(spinor.read_gamma())
    canonical_rotor = (gamma[1] - gamma[6]) @ raw_s
    canonical_derivative = np.einsum("ab,bir->air", canonical_rotor, derivative)
    _, _, canonical_gamma, _, _ = operator.frame()
    canonical_gamma = np.array(canonical_gamma)
    physical_gamma = np.array(struct.unpack_from(
        "<11264b", physical.PHYS.read_bytes(), 16392)).reshape(11, 32, 32)
    physical_to_canonical = [
        [int(z.real), int(z.imag)] for z in
        [np.trace(canonical_rotor @ physical_gamma[a]
                  @ np.linalg.inv(canonical_rotor) @ canonical_gamma[a])
         / np.trace(canonical_gamma[a] @ canonical_gamma[a])
         for a in range(11)]
    ]
    assert physical_to_canonical == [[0, -1], [0, -1]] + [[1, 0]] * 9
    assert all(np.array_equal(canonical_rotor @ physical_gamma[a],
                                  complex(*physical_to_canonical[a])
                                  * canonical_gamma[a] @ canonical_rotor)
               for a in range(11))

    reps = np.array(struct.unpack_from("<149248i", physical.REPS.read_bytes(),
                                       2120)).reshape(583, 256)
    reverse128 = np.array([reps[231 + (j + 2) * 32 + a + 16, 128:256]
                           for j in range(9) for a in range(16)])
    hspin = physical_gamma[2:, 16:, 16:]
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: i for i, t in enumerate(triples)}
    failures = []
    mutation_detected = False
    mutation = derivative.copy()
    first = np.argwhere(mutation != 0)[0]
    mutation[tuple(first)] += 1
    for i in range(9):
        for j in range(i + 1, 9):
            v = np.zeros((9, 9), dtype=np.int64)
            v[i, j], v[j, i] = 2, -2
            h84 = np.zeros((84, 84), dtype=np.int64)
            for col, triple in enumerate(triples):
                for pos, axis in enumerate(triple):
                    for new_axis in range(9):
                        if not v[new_axis, axis]:
                            continue
                        changed = triple[:pos] + (new_axis,) + triple[pos + 1:]
                        if len(set(changed)) == 3:
                            parity = sum(changed[a] > changed[b]
                                         for a in range(3) for b in range(a + 1, 3))
                            h84[triple_index[tuple(sorted(changed))], col] += (
                                (-1) ** parity * v[new_axis, axis])
            h128 = (np.kron(v, np.eye(16, dtype=np.int64))
                    + np.kron(np.eye(9, dtype=np.int64),
                              hspin[i] @ hspin[j]))[:128] @ reverse128
            physical_rotation = physical_gamma[2 + i] @ physical_gamma[2 + j]
            canonical_rotation = canonical_gamma[2 + i] @ canonical_gamma[2 + j]
            if not np.array_equal(canonical_rotor @ physical_rotation,
                                  canonical_rotation @ canonical_rotor):
                failures.append([i, j, "spinor_intertwiner"])
            for name, d, rotation in (("FK", derivative, physical_rotation),
                                      ("canonical", canonical_derivative,
                                       canonical_rotation)):
                residual = (np.einsum("ar,pir->pia", h128, d)
                            - np.einsum("pjr,ji->pir", d, h84)
                            + np.einsum("pq,qir->pir", rotation, d))
                if np.any(residual):
                    failures.append([i, j, name, int(np.count_nonzero(residual))])
            if i == 0 and j == 1:
                altered = (np.einsum("ar,pir->pia", h128, mutation)
                           - np.einsum("pjr,ji->pir", mutation, h84)
                           + np.einsum("pq,qir->pir", physical_rotation,
                                       mutation))
                mutation_detected = bool(np.any(altered))
    assert not failures and mutation_detected
    report = {
        "schema": "coupled-vector-320-fk-derivative-frame-v1",
        "passed": True,
        "fk_frame_inverse_scale": 2,
        "fk_active_derivative_nonzero": int(np.count_nonzero(derivative)),
        "canonical_derivative_nonzero": int(np.count_nonzero(canonical_derivative)),
        "transverse_spin9_rotations_checked": 36,
        "rotation_covariance_failures": failures,
        "single_coefficient_mutation_detected": mutation_detected,
        "physical_to_canonical_gamma_axis_factors": physical_to_canonical,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ACTIVE, FK, physical.PHYS, physical.REPS,
                          Path(spinor.__file__), Path(operator.__file__),
                          Path(__file__))},
        "boundary": "The archived FK rotor, not the separate unit-Fock H rotor, yields a Spin9-covariant physical 84-to-128 derivative in the displayed 16-generator active sector. The first two Clifford axes also differ by imaginary factors, so the null-leg and charge-dual operator join still requires care. This is not a coupled scalar matrix, Smith valuation, or irreducibility certificate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "rotations": 36, "failures": failures}))


if __name__ == "__main__":
    main()
