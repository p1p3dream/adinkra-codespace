#!/usr/bin/env python3
"""Bind remote grade-eight assembly-only reports before full image launch."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
SOURCE_AUDIT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
I64 = P06 / "actual-image-curvature-fourform-grade8-full47-i64-preflight-v2.json"
CUDA = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade8_assembly_preflight_v1.cu"
RUN = P06 / "curvature-fourform-grade8-full47-assembly-v1"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-assembly-only-gpu-binder-v1.json"
LIMIT = (1 << 63) - 1


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    manifest, source_audit, bounds = (json.loads(path.read_text()) for path in
                                      (MANIFEST, SOURCE_AUDIT, I64))
    assert manifest["passed"] and source_audit["passed"] and bounds["passed"]
    assert len(manifest["entries"]) == len(bounds["entries"]) == 47
    assert "image<<<65536,128>>>" not in CUDA.read_text()
    rows = []
    input_paths = [MANIFEST, SOURCE_AUDIT, I64, CUDA, RUN / "run.log"]
    for index, (source, bound) in enumerate(zip(manifest["entries"], bounds["entries"])):
        assert source["payload_sha256"] == bound["payload_sha256"]
        normal = RUN / f"column{index:02d}-normal.json"
        replay = RUN / f"column{index:02d}-replay.json"
        report = json.loads(normal.read_text())
        assert normal.read_bytes() == replay.read_bytes()
        assert report["passed"] and report["schema"] == "p06-grade8-assembly-only-preflight-v1"
        assert report["source_grade"] == source["formal_degree"]
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        assert report["max_block"] == 222 and report["raw_nonzero"] > 0
        assert report["mapped_atomic_contributions"] == bound["mapped_atomic_contributions"]
        assert report["raw_max_abs"] <= bound["per_cell_order_independent_abs_bound"]
        assert report["image_i64_runtime_bound"] == report["raw_max_abs"] * 4620 * 222 < LIMIT
        assert report["membership_i64_runtime_bound"] == report["raw_max_abs"] * 14400 * 222 < LIMIT
        assert report["image_i64_runtime_bound"] <= bound["image_i64_prelaunch_bound"]
        assert report["membership_i64_runtime_bound"] <= bound["membership_i64_prelaunch_bound"]
        input_paths.extend((normal, replay, RUN / f"column{index:02d}-normal.log",
                            RUN / f"column{index:02d}-replay.log"))
        rows.append({"index": index, "source_grade": source["formal_degree"],
                     "normal_sha256": sha(normal), "replay_sha256": sha(replay),
                     "raw_nonzero": report["raw_nonzero"],
                     "raw_max_abs": report["raw_max_abs"],
                     "mapped_atomic_contributions": report["mapped_atomic_contributions"],
                     "image_i64_runtime_bound": report["image_i64_runtime_bound"],
                     "membership_i64_runtime_bound": report["membership_i64_runtime_bound"]})
    for mode in ("memcheck", "synccheck"):
        path = RUN / f"column11-{mode}.json"
        log = RUN / f"column11-{mode}.log"
        assert path.read_bytes() == (RUN / "column11-normal.json").read_bytes()
        assert "ERROR SUMMARY: 0 errors" in log.read_text()
        input_paths.extend((path, log))
    assert "all47 assembly-only run complete" in (RUN / "run.log").read_text()
    result = {
        "schema": "p06-grade8-full47-assembly-only-gpu-binder-v1",
        "passed": True,
        "columns": 47,
        "all_normal_replay_byte_equal": True,
        "sanitizer_column": 11,
        "sanitizer_memcheck_errors": 0,
        "sanitizer_synccheck_errors": 0,
        "max_raw_abs": max(row["raw_max_abs"] for row in rows),
        "max_image_i64_runtime_bound": max(row["image_i64_runtime_bound"] for row in rows),
        "max_membership_i64_runtime_bound": max(row["membership_i64_runtime_bound"] for row in rows),
        "entries": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in input_paths},
        "scope": "All47 grade-eight source payloads passed assembly-only PBW H/B equality and strict signed-64-bit runtime product guards. Normal/replay reports are byte equal, and worst-column memcheck/synccheck have zero errors. No image or membership kernel was launched by this preflight; GPU C/Fhat ranks and null selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), result["max_raw_abs"])


if __name__ == "__main__":
    main()
