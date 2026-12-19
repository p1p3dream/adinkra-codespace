#!/usr/bin/env python3
"""Seal the transverse 144 source streams and partial N-rank witness."""

import hashlib
import json
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
run = base / "psi-transverse-144-stream-v1"
partial = json.loads((run / "partial-144-rank.json").read_text())
assert partial["passed"] and partial["field_source_common_scale"] == 18
inputs = [
    run / "partial-144-rank.json",
    root / "cuda/p06_psi_transverse_144_stream_v1.cu",
    root / "scripts/offshell11/p06_psi_q0_10001_144_export.py",
    root / "scripts/offshell11/p06_psi_q2_144_partial_rank.py",
    base / "actual-image-psi-q0-10001-144.json",
    base / "actual-image-psi-q2-theta21-30001-144-sources.json",
    base / "psi-q1-01001-144-membership-v1/seal.json",
]
checks = {}
for chirality in ("plus", "minus"):
    for name in ("q0-10001", "q2-30001-1", "q2-30001-2"):
        stem = f"{chirality}-{name}"
        binary = []
        reports = []
        for mode in ("", "-replay", "-memcheck", "-synccheck"):
            path = run / f"{stem}{mode}.bin"
            report = run / f"{stem}{mode}.json"
            binary.append(path.read_bytes())
            reports.append(report.read_bytes())
            inputs += [path, report]
        assert len(set(binary)) == len(set(reports)) == 1
        stats = json.loads(reports[0])
        assert stats["passed"] and stats["matrix_cells"] == 1555174
        assert stats["membership_nonzero"][:2] == [0, 0]
        assert stats["membership_nonzero"][2] == (0 if name == "q0-10001" else 54526)
        for mode in ("memcheck", "synccheck"):
            log = run / f"{stem}-{mode}.log"
            assert "ERROR SUMMARY: 0 errors" in log.read_text()
            inputs.append(log)
        checks[stem] = {
            "M_plus_M_minus_N_old_nonzero": stats["membership_nonzero"],
            "Fhat_nonzero": stats["image_nonzero"],
            "four_mode_bin_sha256": hashlib.sha256(binary[0]).hexdigest(),
        }
    for branch in ("C_plus", "C_minus"):
        entry = partial["results"][chirality][branch]
        assert entry["N_old_rank_trace_survivor_plus_two_q1_01001"] == 2
        assert entry["trace_survivor_q1_copy1_minor"] != 0
        assert entry["trace_survivor_Fhat_nonzero"] == 8703

seal = {
    "schema": "p06-psi-q2-144-partial-seal-v1",
    "passed": True,
    "checks": checks,
    "input_sha256": {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Exact p=z transverse 144 source and image screen. The trace16 survivor fails N_old on both 144 chiralities, and q1 01001×2 cannot repair it. q2 inert 01001 and 11001×2 remain untested.",
}
target = run / "partial-144-seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
