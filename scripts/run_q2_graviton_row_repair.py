#!/usr/bin/env python3
"""Bind frozen inputs, run GPU row repair, and retain reproducible receipts.

CPU work: metadata, file integrity, process control, and report serialization.
All coefficient construction, comparisons, and sparse reductions run on GPU.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


QF_SHA = "8a7856ebaa1ffcd3f4f4c7a2468238f7dc06c955e327b3e0f7851b135a7f2458"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require_hash(path, expected):
    got = sha(path)
    if got != expected:
        raise ValueError(f"Content mismatch: {path}, expected {expected}, got {got}")
    return got


def write(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2) + "\n")
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output", default="results/q2_graviton_row_repair_v1")
    parser.add_argument("--binary", default="results/q2_graviton_row_repair_v1/row_repair")
    args = parser.parse_args()
    root = args.root.resolve()
    output = root / args.output
    output.mkdir(parents=True, exist_ok=True)
    binary = root / args.binary
    src = root / "cuda/q2_graviton_qf_row_repair.cu"
    qf = root / "results/q1_ph44/q1_post_f_qf_intertwiner_v1.bin"
    batches = root / "results/adynkra_11d_common_parent_q1_ppsi_pref_curl_all_intervals_gpu_v1.json"
    provenance = root / "results/adynkra_11d_common_parent_q1_ppsi_pref_curl_bulk_provenance_gpu_v2.json"
    records = json.loads(batches.read_text())["intervals"]
    prov = json.loads(provenance.read_text())["intervals"]
    if sorted(x["ordinal"] for x in records) != list(range(56)):
        raise ValueError("Incomplete or duplicate interval inventory")
    if sorted(x["ordinal"] for x in prov) != list(range(56)):
        raise ValueError("Incomplete or duplicate provenance inventory")
    prov = {x["ordinal"]: x for x in prov}
    authority = {
        "qf": require_hash(qf, QF_SHA),
        "batch_receipt": sha(batches), "provenance_receipt": sha(provenance),
        "source": sha(src), "binary": sha(binary), "runner": sha(Path(__file__)),
    }
    started = time.monotonic()
    summaries = []
    state = {"state": "running", "completed": 0, "total": 56, "authority": authority}
    write(output / "status.json", state)
    try:
        for item in sorted(records, key=lambda x: x["ordinal"]):
            ordinal = item["ordinal"]
            proof = prov[ordinal]
            payload = root / item["payload"]
            expected = item["payload_sha256_device"]
            if expected != proof["batch_payload_sha256_device"]:
                raise ValueError("Batch/provenance authority disagreement")
            require_hash(payload, expected)
            require_hash(root / proof["provenance_payload"], proof["provenance_payload_sha256_device"])
            if item["source_archive"] != proof["source_archive"] or item["source_archive_sha256_device"] != proof["source_archive_sha256_device"]:
                raise ValueError("Source interval authority disagreement")
            if item["forward_residuals"] or proof["full_modular_replay_residuals"]:
                raise ValueError("Input forward replay is not clean")
            parts = Path(item["source_archive"]).stem.split("_")
            mask, free = int(parts[-2], 16), int(parts[-1])
            prefix = output / f"interval_{ordinal:02d}"
            cmd = [str(binary), str(qf), str(payload), hex(mask), str(free), str(prefix)]
            result = subprocess.run(cmd, text=True, capture_output=True, check=False)
            prefix.with_suffix(".log").write_text(result.stdout + result.stderr)
            if result.returncode:
                raise RuntimeError(f"Interval {ordinal} failed: {result.stderr.strip()}")
            report = json.loads(prefix.with_suffix(".json").read_text())
            if not report["passed"] or report["complete_coupled_residual"]:
                raise ValueError("Unexpected claim or failed replay")
            for field in ("legacy_sign_only_replay_mismatches", "independent_reference_mismatches"):
                if report[field]:
                    raise ValueError(f"Nonzero {field}")
            report["ordinal"] = ordinal
            report["input_sha256"] = expected
            report["output_sha256"] = sha(prefix.with_suffix(".bin"))
            report["output_path"] = str(prefix.relative_to(root)) + ".bin"
            report["provenance_sha256"] = proof["provenance_payload_sha256_device"]
            summaries.append(report)
            state.update(completed=len(summaries), latest=ordinal)
            write(output / "status.json", state)
            print(result.stdout.strip(), flush=True)
        totals = {
            field: sum(x[field] for x in summaries)
            for field in ("output_rows", "legacy_duplicate_keys", "legacy_key_order_descents",
                          "corrected_residue_coordinates", "corrected_support_coordinates")
        }
        report = {
            "schema": "q2-graviton-qf-row-repair-batch-v1", "passed": True,
            "complete_coupled_residual": False, "intervals": summaries, "totals": totals,
            "authority": authority, "wall_seconds": time.monotonic() - started,
            "cpu_role": "metadata, file integrity, process control, serialization; no coefficient arithmetic",
            "scope": "56 frozen archive intervals only, not all exterior masks or momenta",
            "next_blockers": [
                "The repaired q1 export belongs to the preceding grade; q2 needs Ph24 raising, Ph14 torsion and Ppsi109 target action",
                "Complete all contributors, including the undefined PH physical section, or explicitly restrict the category",
                "Carry exact provenance into the coupled residual and certify all relevant coverage",
            ],
        }
        write(output / "report.json", report)
        state.update(state="complete", wall_seconds=report["wall_seconds"], totals=totals)
        write(output / "status.json", state)
    except Exception as exc:
        state.update(state="failed", error=str(exc))
        write(output / "status.json", state)
        raise


if __name__ == "__main__":
    main()
