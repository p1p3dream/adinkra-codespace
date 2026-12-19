#!/usr/bin/env python3
"""Independent exact sparse all-row audit of complete 29-channel grade12 source."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod
from p06_grade12_geometric_stream_independent_audit import scan_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-full29-stream-rank.json"
PART23 = BASE / "actual-image-curvature-fourform-grade12-partial23-stream-rank.json"
FINAL = BASE / "actual-image-curvature-fourform-grade12-final6-hook-manifest.json"
INVENTORY = BASE / "actual-image-curvature-fourform-grade12-regular-hom-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-full29-stream-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipt = json.loads(PRIMARY.read_text())
    part23 = json.loads(PART23.read_text())
    final = json.loads(FINAL.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert all(x["passed"] for x in (receipt, part23, final, inventory))
    assert receipt["typed_columns"] == 29 and receipt["complete_strict_regular_source_family"]
    assert final["complete_regular_source_dimension"] == 29
    assert sha(PART23) == receipt["input_sha256"][str(PART23.relative_to(ROOT))]
    assert sha(FINAL) == receipt["input_sha256"][str(FINAL.relative_to(ROOT))]
    assert len(final["new_typed_hook_columns"]) == 6
    geometric = json.loads((BASE / "actual-image-curvature-fourform-grade12-geometric-manifest.json").read_text())
    hook17 = json.loads((BASE / "actual-image-curvature-fourform-grade12-partial17-hook-manifest.json").read_text())
    reused = json.loads((BASE / "actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json").read_text())
    entries = [(x, BASE / "curvature-fourform-grade12-geometric-stream-v1")
               for x in geometric["geometric_calibration_columns"]] + [
               (x, BASE / "curvature-fourform-grade12-partial17-stream-v1")
               for x in hook17["new_typed_hook_columns"]]
    assert len(entries) == 17
    columns = [parse(run / f"{entry['name']}.bin", entry["formal_degree"])
               for entry, run in entries]
    columns.append(parse(BASE / "curvature-fourform-grade12-partial23-stream-v1/q3-theta18-00100-extra.bin",14))
    for entry in reused["entries"]:
        assert entry["momentum_degree_grade12"] == entry["momentum_degree_grade16"] + 2
        assert entry["theta_degree"] + entry["formal_degree"] == 32
        columns.append(parse(ROOT / entry["stream"], entry["formal_degree"]))
    assert len(columns) == 23
    run = BASE / "curvature-fourform-grade12-final6-stream-v1"
    mode_checks = 0
    for entry in final["new_typed_hook_columns"]:
        name, degree = entry["name"], entry["formal_degree"]
        binary = run / f"{name}.bin"
        report = json.loads((run / f"{name}.json").read_text())
        assert report["passed"] and report["source_grade"] == degree
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        assert sha(binary) == receipt["final_six_four_modes"][name]["primary_sha256"]
        assert sha(ROOT / entry["payload"]) == entry["payload_sha256"]
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(run / f"{name}-{mode}.bin") == sha(binary)
            assert sha(run / f"{name}-{mode}.json") == sha(run / f"{name}.json")
            if mode != "replay":
                assert (run / f"{name}-{mode}.log").read_text().strip().endswith(
                    "ERROR SUMMARY: 0 errors")
            mode_checks += 1
        assert sha(run / f"{name}-mutation.bin") != sha(binary)
        columns.append(parse(binary, degree))
    assert len(columns) == 29
    assert receipt["ordered_columns"] == part23["ordered_columns"] + [
        x["name"] for x in final["new_typed_hook_columns"]]
    branches = {}
    for branch, op in (("plus",1),("minus",2)):
        saved = receipt["branches"][branch]
        kernel = saved["C_integer_kernel_basis"]
        assert len(kernel) == 26 and all(len(x) == 29 for x in kernel)
        assert rank_mod(kernel) == 26
        assert rank_mod([x["row"] for x in saved["C_witnesses"]]) == 3
        count = 0
        for channel in (op,3):
            for cell in set().union(*(col[channel].keys() for col in columns)):
                row = [col[channel].get(cell,0) for col in columns]
                assert all(sum(a*b for a,b in zip(row,vector))==0 for vector in kernel)
                count += 1
        assert count == saved["C_rows_checked"] == 60612
        rank,joint_count = scan_rank(columns,(op,3,0),29)
        assert rank == saved["C_plus_Fhat_rank"] == 7
        assert joint_count == saved["joint_rows_checked"] == 69658
        assert saved["constrained_longitudinal120_image_rank"] == 4
        branches[branch] = {"constraint_rank":3,"kernel_dimension":26,
                            "constraint_rows":count,"joint_rank":rank,
                            "joint_rows":joint_count,
                            "nonnull_longitudinal120_image_rank":4}
    result = {"schema":"p06-grade12-full29-stream-independent-audit-v1","passed":True,
              "primary_sha256":sha(PRIMARY),"final_manifest_sha256":sha(FINAL),
              "hom_inventory_independent_sha256":sha(INVENTORY),
              "columns":29,"final_six_mode_identity_checks":mode_checks,
              "branches":branches,
              "scope":"Complete homogeneous grade12 strict source-level regular-G4 family on normalized nonnull p=z longitudinal120, with exact C_sigma/Fhat ranks. No null selector, image-only descent, poles, mixed-grade or off-shell conclusion."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches)


if __name__=="__main__":main()
