#!/usr/bin/env python3
"""Four-mode exact grade28 q1 regular-G4 constrained-source exclusion."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade20_q1_five_column_join import sparse
from p06_grade20_q1_longitudinal_source import reverse32, theta_sign

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade28-q1-longitudinal-stream-v1"
SOURCE = P06 / "actual-image-curvature-fourform-grade28-q1-longitudinal-source.json"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade28-q1-theta30-longitudinal.bin"
MUTATION = P06 / "actual-image-curvature-fourform-grade28-q1-theta30-longitudinal-mutation.bin"
KOSZUL = P06 / "actual-image-curvature-fourform-koszul-finite-presentation.json"
OUT = P06 / "actual-image-curvature-fourform-grade28-regular-g4-source-no-go.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source = json.loads(SOURCE.read_text())
    koszul = json.loads(KOSZUL.read_text())
    assert source["passed"] and source["payload_sha256"] == sha(PAYLOAD)
    assert koszul["passed"]
    blob = PAYLOAD.read_bytes()
    assert blob[:8] == b"P06PSGH1" and struct.unpack_from("<I", blob, 8)[0] == 2
    records = [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(2)]
    assert all(mask.bit_count() == 2 for mask, _ in records)
    recovered = sorted((reverse32(mask), value * theta_sign(mask, 30))
                       for mask, value in records)
    assert recovered == [tuple(pair) for pair in source["formal_records"]]
    assert len(blob) == 36
    mutated_blob = MUTATION.read_bytes()
    assert len(mutated_blob) == len(blob) and mutated_blob[:16] == blob[:16]
    assert struct.unpack_from("<q", mutated_blob, 16)[0] == records[0][1] + 1

    binary = RUN / "q1-theta30.bin"
    report = RUN / "q1-theta30.json"
    normal = json.loads(report.read_text())
    assert normal["passed"] and normal["source_grade"] == 2
    assert normal["target_weight"] == [2, 2, 2, 0, 0]
    assert normal["matrix_cells"] == normal["matrix_checks"] == 1639960
    assert normal["membership_nonzero"] == [4, 4, 60608]
    assert normal["membership_first_cell"] == [740788, 740788, 13884]
    assert normal["membership_first_value"] == [-31680, 31680, -16640]
    assert normal["image_nonzero"] == 548
    rows = sparse(binary, 2)
    assert [len(rows[i]) for i in range(4)] == [548, 4, 4, 60608]
    assert [rows[i][c] for i, c in ((1, 740788), (2, 740788), (3, 13884))] == [-31680, 31680, -16640]
    bindings = {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, PAYLOAD, MUTATION, KOSZUL, binary, report)}
    for mode in ("replay", "memcheck", "synccheck"):
        for extension in ("bin", "json"):
            path = RUN / f"q1-theta30-{mode}.{extension}"
            assert sha(path) == sha(RUN / f"q1-theta30.{extension}")
            bindings[str(path.relative_to(ROOT))] = sha(path)
        log = RUN / f"q1-theta30-{mode}.log"
        if mode in ("memcheck", "synccheck"):
            assert "ERROR SUMMARY: 0 errors" in log.read_text()
        bindings[str(log.relative_to(ROOT))] = sha(log)
    mutant_binary = RUN / "q1-theta30-mutation.bin"
    mutant_report = RUN / "q1-theta30-mutation.json"
    mutant = json.loads(mutant_report.read_text())
    assert sha(mutant_binary) != sha(binary)
    assert mutant["membership_first_value"] == [-35640, 35640, -18720]
    assert mutant["image_max_abs"] == 5940 != normal["image_max_abs"]
    bindings[str(mutant_binary.relative_to(ROOT))] = sha(mutant_binary)
    bindings[str(mutant_report.relative_to(ROOT))] = sha(mutant_report)
    receipt = {
        "schema": "p06-grade28-regular-G4-source-no-go-v1",
        "passed": True,
        "complete_regular_source_family": "One map only: q1 theta30 00100, Z3(i_p A); q0 theta28 does not descend through regular ker P_G.",
        "cyclic_adapter": "Two P06PSGH1 records of bitcount2, exact reverse32/metric phase roundtrip to formal Z3(B); no header-only or theta-degree30 mask is passed to CUDA.",
        "four_gpu_modes": "normal, replay, memcheck, synccheck byte-identical; sanitizer error summaries zero",
        "all_row_supports": {"Fhat": 548, "M_plus": 4, "M_minus": 4, "N_old": 60608},
        "first_residual_cells": {"M_plus": [740788, -31680], "M_minus": [740788, 31680],
                                 "N_old": [13884, -16640]},
        "mutation": "First source coefficient +1 changes binary SHA and residual first values to [-35640,+35640,-18720].",
        "inference": "The sole grade28 regular-descending source channel has nonzero M_plus, M_minus, and N_old on the longitudinal Spin10 highest. Covariance and polynomial density exclude any nonzero global source map in C_plus or C_minus in this bounded category. Its raw Fhat image does not repair source membership.",
        "scope": "Complete homogeneous grade28 strict regular-G4 source category only. Image-only descent modulo ker Fhat, other grades, mixed-grade combinations, and other parent/compensator constructions remain open.",
        "input_sha256": bindings,
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
