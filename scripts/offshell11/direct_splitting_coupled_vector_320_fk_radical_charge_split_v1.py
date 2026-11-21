#!/usr/bin/env python3
"""Exact canonical active/radical charge split from the archived FK rotor."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    raw = np.frombuffer(FK.read_bytes(), dtype="<i8", count=2048,
                        offset=176).reshape(32, 32, 2)
    rotor = raw[..., 0] + 1j * raw[..., 1]
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    assert np.array_equal(rotor @ inverse2, 2 * np.eye(32))
    raw_s = np.array(struct.unpack_from("<2048i", physical.PHYS.read_bytes(), 8))
    raw_s = raw_s.reshape(32, 32, 2)
    raw_s = raw_s[..., 0] + 1j * raw_s[..., 1]
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ raw_s
    canonical_split = s @ inverse2.T
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    signed_reverse = np.fliplr(np.diag(phase))
    expected = np.zeros((32, 32), dtype=np.complex128)
    expected[:16, :16] = -2 * signed_reverse
    expected[16:, 16:] = 2 * signed_reverse
    assert np.array_equal(canonical_split, expected)
    assert np.count_nonzero(canonical_split) == 32
    assert all(abs(canonical_split[i, 15 - i]) == 2 for i in range(16))
    assert all(abs(canonical_split[16 + i, 31 - i]) == 2 for i in range(16))
    _, _, gamma, _, _ = operator.frame()
    # Charge covectors use a signed reversal. PBW generators instead carry
    # the primal Spin9 module, which must be checked by rotor conjugation.
    raw_p = np.array(struct.unpack_from("<11264b", physical.PHYS.read_bytes(),
                                         16392)).reshape(11, 32, 32)
    checks = 0
    for i in range(9):
        for j in range(i + 1, 9):
            rotation = np.array(gamma[2 + i]) @ np.array(gamma[2 + j])
            assert not np.any(rotation[:16, 16:])
            assert not np.any(rotation[16:, :16])
            pbw = inverse2 @ raw_p[2 + i] @ raw_p[2 + j] @ rotor / 2
            assert np.array_equal(pbw, rotation)
            checks += 2 * 16 * 16
    changed = canonical_split.copy()
    changed[0, 15] += 1
    assert not np.array_equal(changed, expected)
    report = {
        "schema": "coupled-vector-320-fk-radical-charge-split-v1",
        "passed": True,
        "canonical_32_by_32_nonzero": 32,
        "radical_first16_rule": "canonical label a = -phase[a] times formal radical label 15-a, in the two-times inverse-rotor numerator",
        "active_second16_rule": "canonical label 16+a = +phase[a] times formal active label 15-a, in the two-times inverse-rotor numerator",
        "abstract_spinor_to_formal_radical_rule": "Abstract primal spinor label a maps to phase[a] times formal radical PBW generator a. Unlike charge covectors, PBW labels are not reversed.",
        "spin9_rotation_block_checks": checks,
        "single_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (FK, physical.PHYS, Path(spinor.__file__),
                          Path(operator.__file__), Path(__file__))},
        "boundary": "Exact charge-covector split and independent primal PBW Spin9 rotation check in all 36 planes. Charge labels and PBW generator labels are distinct. This does not prove a regular-DVR lift.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "nonzero": 32, "rotation_checks": checks}))


if __name__ == "__main__":
    main()
