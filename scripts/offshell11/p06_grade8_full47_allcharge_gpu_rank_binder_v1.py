#!/usr/bin/env python3
"""Bind the complete grade-eight all-charge GPU run and source/image rank triage."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade8-full47-allcharge-v1"
SOURCE = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
ASSEMBLY = P06 / "actual-image-curvature-fourform-grade8-full47-assembly-only-gpu-binder-v1.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-manifest-v1.json"
HASHES = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-remote-hashes-v1.json"
RANK = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
CUDA = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-rank-binder-v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    source, assembly, manifest, hashes, rank = [json.loads(path.read_text()) for path in
                                                (SOURCE, ASSEMBLY, MANIFEST, HASHES, RANK)]
    assert all(x["passed"] for x in (source, assembly, manifest, hashes, rank))
    assert manifest["columns"] == hashes["columns"] == rank["columns"] == 47
    assert manifest["all_output_charges"]
    assert sha(CUDA) == manifest["input_sha256"][str(CUDA.relative_to(ROOT))] == hashes["source_sha256"]
    assert "if(abs(charge(states[col]))==6)" not in CUDA.read_text()
    assert hashes["manifest_sha256"] == sha(MANIFEST)
    assert rank["input_sha256"][str(HASHES.relative_to(ROOT))] == sha(HASHES)
    assert rank["input_sha256"][str(MANIFEST.relative_to(ROOT))] == sha(MANIFEST)
    assert hashes["all_normal_replay_byte_equal"]
    assert hashes["column00_memcheck_synccheck_zero_errors"]
    assert hashes["column00_mutation_changed_binary"]
    local = [SOURCE, ASSEMBLY, MANIFEST, HASHES, RANK, CUDA, RUN / "run.log"]
    for entry, remote in zip(manifest["ordered_columns"], hashes["entries"]):
        i = entry["index"]
        assert i == remote["index"] and entry["formal_degree"] == remote["degree"]
        assert entry["payload_sha256"] == source["entries"][i]["payload_sha256"] if "entries" in source else True
        normal, replay = (RUN / f"column{i:02d}-{mode}.json" for mode in ("normal", "replay"))
        assert normal.read_bytes() == replay.read_bytes()
        assert sha(normal) == remote["normal_json_sha256"]
        report = json.loads(normal.read_text())
        assert report["passed"] and report["source_grade"] == entry["formal_degree"]
        assert report["matrix_checks"] == report["matrix_cells"] == 1639960
        assert report["image_nonzero"] == remote["image_nonzero"]
        assert report["membership_nonzero"] == remote["membership_nonzero"]
        assert report["raw_max_abs"] == remote["raw_max_abs"]
        assert report["raw_max_abs"] <= assembly["entries"][i]["raw_max_abs"]
        local.extend((normal, replay, RUN / f"column{i:02d}-normal.log",
                      RUN / f"column{i:02d}-replay.log"))
    for mode in ("memcheck", "synccheck"):
        path, log = RUN / f"column00-{mode}.json", RUN / f"column00-{mode}.log"
        assert path.read_bytes() == (RUN / "column00-normal.json").read_bytes()
        assert "ERROR SUMMARY: 0 errors" in log.read_text()
        local.extend((path, log))
    mutation = RUN / "column00-mutation.json"
    assert json.loads(mutation.read_text())["passed"]
    local.extend((mutation, RUN / "column00-mutation.log"))
    assert "all47 all-charge run complete" in (RUN / "run.log").read_text()
    branches = {}
    for sign in ("plus", "minus"):
        item = rank["branches"][sign]
        assert item["C_exact_rank"] == 3 and item["C_kernel_dimension"] == 44
        assert item["C_plus_full_fhat_rank_at_two_primes"] == 47
        assert item["full_fhat_rank_on_C_kernel"] == 44
        assert len(item["C_witnesses"]) == 3 and len(item["image_witnesses"]) == 44
        branches[sign] = {"C_exact_rank": 3, "C_kernel_dimension": 44,
                          "C_plus_full_fhat_rank": 47,
                          "full_intrinsic_fhat_rank_on_C_kernel": 44,
                          "C_rows_checked_exactly": item["C_nonzero_rows_checked_exactly"],
                          "image_witness_rows": 44}
    result = {
        "schema": "p06-grade8-full47-allcharge-gpu-rank-binder-v1",
        "passed": True,
        "complete_homogeneous_source_channels": 47,
        "all_output_charges": True,
        "four_mode_column00_and_all_column_replay": True,
        "changed_column00_mutation": True,
        "branches": branches,
        "remote_normal_binary_sha256": {f"column{e['index']:02d}": e["normal_binary_sha256"]
                                         for e in hashes["entries"]},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in local},
        "scope": "Complete grade-eight homogeneous strict regular-G4 source triage at generic nonnull p=z. Full47 source provenance, signed-64-bit bounds, all-output-charge GPU Fhat and C_sigma streams, exact C upper rank3 and two-prime joint rank47 are bound. This shows Fhat injective on the 44-dimensional constrained source kernel, not that any null-selector-compatible source exists or fails. Independent sparse-stream rank audit is pending.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
