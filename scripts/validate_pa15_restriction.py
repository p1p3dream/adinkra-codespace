#!/usr/bin/env python3
"""Metadata-only orchestration of the PA15 GPU certificate and negative tests."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    root, binary, source, out = [p.resolve() for p in
                                (args.root, args.binary, args.source, args.out)]
    out.mkdir(parents=True, exist_ok=True)
    report_path = root / "results/adynkra_11d_common_parent_q1_full_lossless_replay_v2.json"
    report = json.loads(report_path.read_text())
    candidate_report = root / "results/adynkra_11d_common_parent_q1_pa_degree17_exact_kernel_candidate_gpu_v2.json"
    candidate = json.loads(candidate_report.read_text())
    basis = root / candidate["output"]["path"]
    if sha(basis) != candidate["output"]["sha256_device"]:
        raise RuntimeError("basis provenance mismatch")
    if not report["passed"] or report["final_ranks"]["PA"] != [30, 30, 30]:
        raise RuntimeError("parent authority not accepted")
    lines = ["PA15_ARCHIVES_V1"]
    for interval in report["intervals"]:
        if interval["kind"] != "all87_full":
            continue
        archive = interval["lossless_device_replay_export"]
        lines.append("\t".join(map(str, [interval["ordinal"], interval["mask"],
            interval["free_spinor"], archive["bytes"], archive["sha256"], archive["path"]])))
    manifest = out / "archives.tsv"
    manifest.write_text("\n".join(lines) + "\n")
    gamma = root / "results/universal_covariant_inventory/direct_spinor_superderivative_gamma_v1.bin"
    tests = []

    def run(name, input_basis=basis, input_manifest=manifest, expected=0, message=None):
        prefix = out / name
        if prefix.with_suffix(".json").exists():
            raise RuntimeError(f"test output already exists: {prefix}")
        command = [str(binary), str(input_basis), str(input_manifest), str(root),
                   str(prefix), str(source), str(gamma)]
        result = subprocess.run(command, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, check=False)
        (out / (name + ".log")).write_text(result.stdout)
        print(result.stdout, end="", flush=True)
        if result.returncode != expected or (message and message not in result.stdout):
            raise RuntimeError(f"{name}: unexpected result {result.returncode}")
        tests.append({"name": name, "exit_code": result.returncode, "passed": True})
        return json.loads(prefix.with_suffix(".json").read_text()) if expected in (0, 2) else None

    first = run("baseline")
    second = run("repeat")
    for key in ("restricted_ranks", "witness_sha256_device", "minor_determinants", "pivot_rows"):
        if first[key] != second[key]:
            raise RuntimeError(f"determinism failed: {key}")
    if first["restricted_ranks"] != [15, 15, 15] or first["duplicate_row_mutation_ranks"] != [14, 14, 14]:
        raise RuntimeError("rank or mutation result mismatch")
    damaged = out / "mutated_basis.bin"
    raw = bytearray(basis.read_bytes())
    raw[104] ^= 1
    damaged.write_bytes(raw)
    run("reject_mutated_basis", input_basis=damaged, expected=1, message="candidate basis SHA mismatch")
    wrong = out / "wrong_mask.tsv"
    row = lines[1].split("\t")
    row[1] = "0"
    wrong.write_text(lines[0] + "\n" + "\t".join(row) + "\n")
    run("reject_wrong_mask", input_manifest=wrong, expected=1, message="validation errors=")
    partial = out / "partial.tsv"
    partial.write_text("\n".join(lines[:2]) + "\n")
    bounded = run("partial_not_complete", input_manifest=partial, expected=2)
    if bounded["candidate_span_excluded_from_this_kernel"]:
        raise RuntimeError("partial coverage falsely promoted")
    bindings = {
        "lossless_authority": {"path": str(report_path), "sha256": sha(report_path)},
        "candidate_authority": {"path": str(candidate_report), "sha256": sha(candidate_report)},
        "candidate_basis": {"path": str(basis), "sha256": sha(basis)},
        "gamma": {"path": str(gamma), "sha256": sha(gamma)},
        "source": {"path": str(source), "sha256": sha(source)},
        "sha256_support_source": {"path": str(root / "cuda/common_parent_q2_coefficient_readiness_cuda.cu"),
                                  "sha256": sha(root / "cuda/common_parent_q2_coefficient_readiness_cuda.cu")},
        "binary": {"path": str(binary), "sha256": sha(binary)},
        "baseline_report": {"path": str(out / "baseline.json"), "sha256": sha(out / "baseline.json")},
    }
    summary = {"schema": "adynkra-pa15-restriction-validation-v1", "passed": True,
               "deterministic_witness": True, "tests": tests, "bindings": bindings,
               "host_scientific_arithmetic": False}
    (out / "validation.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
