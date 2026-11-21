#!/usr/bin/env python3
"""Independent all-grade sparse projected-D reduction of fixed theta8 source."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta8_leading_28term_full_symbol_receipt.json"
SOURCE = BASE / "theta8_leading_28term_full_source_abi_independent_audit.json"
ACTION = BASE / "theta8_leading_projected_actions.bin"
EXE = ROOT / "results/theta8_full_grades_independent_reducer"
CODE = ROOT / "scripts/offshell11/theta8_full_grades_independent_reducer.cpp"
OUT = BASE / "theta8_leading_28term_full_symbol_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scan(path: Path, grade: int, count: int) -> None:
    with path.open("rb") as stream:
        assert stream.read(8) == b"TH8OUT01"
        actual, = struct.unpack("<Q", stream.read(8))
        assert actual == count
        prior = -1
        for _ in range(count):
            key, real, imag = struct.unpack("<Qqq", stream.read(24))
            assert key > prior and real == imag == 0
            assert ((key & 0xffffffff) & 65535).bit_count() == grade
            prior = key
        assert stream.read(1) == b""


def main():
    primary = json.loads(PRIMARY.read_text())
    source = json.loads(SOURCE.read_text())
    assert primary["passed"] and source["passed"]
    assert source["all_physical_source_records_exact"] == 24411536
    groups = {
        2: ["3_84p"],
        3: ["3_84p", "4_126", "4_36"],
        4: ["4_126", "4_36", "5_84n"],
        5: ["5_84n"],
    }
    out = {}
    for grade, labels in groups.items():
        files = [BASE / f"theta8_leading_28term_physical_k{label}.bin" for label in labels]
        run = subprocess.run([str(EXE), str(ACTION), str(grade), *(str(p) for p in files)],
                             capture_output=True, text=True, check=True)
        fields = dict(item.split("=") for item in run.stdout.strip().split())
        fields = {key: int(value) for key, value in fields.items()}
        expected = primary["full_target_checks"][str(grade)]
        assert fields["keys"] == expected["target_keys"] and fields["nonzero"] == 0
        path = BASE / f"theta8_leading_28term_full_j{grade}_cpu.bin"
        assert sha(path) == expected["payload_sha256"]
        scan(path, grade, fields["keys"])
        out[str(grade)] = {
            "independent_reducer": fields,
            "producer_sorted_binary_all_zero": fields["keys"],
            "producer_binary_sha256": sha(path),
        }
        print(grade, fields, flush=True)
    assert set(out) == {"2", "3", "4", "5"}
    report = {
        "schema": "direct-splitting-fourform330-theta8-full-symbol-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "source_abi_independent_sha256": sha(SOURCE),
        "action_sha256": sha(ACTION),
        "independent_reducer_code_sha256": sha(CODE),
        "independent_reducer_binary_sha256": sha(EXE),
        "grades": out,
        "scope": "For one fixed 28-term Spin9-scalar theta8 source, independent sparse reducer finds projected ordinary theta derivative zero on every key at radical target grades2,3,4,5. Structural absence of outer grades, scalar contraction, covariance and momentum lift require separate receipts.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
