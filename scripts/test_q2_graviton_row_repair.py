#!/usr/bin/env python3
"""Negative GPU input-gate tests. Mutations affect temporary copies only."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    root = args.root.resolve()
    out = root / "results/q2_graviton_row_repair_v1"
    binary = out / "row_repair"
    qf = root / "results/q1_ph44/q1_post_f_qf_intertwiner_v1.bin"
    batch = root / "results/q1_pref_curl/all_intervals_v1/interval_01.bin"
    results = []
    with tempfile.TemporaryDirectory(prefix="q2-row-negative-") as directory:
        tmp = Path(directory)
        def run(name, operator=qf, payload=batch, mask="0x00ffff00", free="8", expected="input validation"):
            prefix = tmp / name
            proc = subprocess.run([str(binary), str(operator), str(payload), mask, free, str(prefix)],
                                  text=True, capture_output=True, check=False)
            assert proc.returncode != 0, f"Mutation accepted: {name}"
            assert expected in proc.stderr, f"Unexpected failure: {proc.stderr}"
            assert not prefix.with_suffix(".bin").exists(), "Failed input published rows"
            results.append({"name": name, "rejected": True, "error": proc.stderr.strip()})
        run("wrong_free_spinor", free="9")
        run("wrong_exterior_mask", mask="0x017ffe80")
        run("out_of_range_free_spinor", free="32", expected="interval type")
        altered = bytearray(batch.read_bytes())
        altered[232] ^= 1  # First copy-resolved column descriptor.
        bad_batch = tmp / "bad_descriptor.bin"
        bad_batch.write_bytes(altered)
        run("column_descriptor_mutation", payload=bad_batch)
        truncated = tmp / "truncated.bin"
        truncated.write_bytes(batch.read_bytes()[:-1])
        run("truncated_payload", payload=truncated, expected="batch layout")
        altered = bytearray(qf.read_bytes())
        altered[216 + 8] ^= 2  # Coefficient byte, without changing its residue authority.
        bad_qf = tmp / "bad_operator.bin"
        bad_qf.write_bytes(altered)
        run("operator_coefficient_mutation", operator=bad_qf)
    report = {"passed": True, "tests": results, "scope": "GPU binary input gates, not a mathematical completeness proof"}
    (out / "negative_tests.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"passed: {len(results)} rejected mutations; no failed input emitted a payload")


if __name__ == "__main__":
    main()
