#!/usr/bin/env python3
"""Seal the exact two-chirality theta19 01001 source and image screen."""

import hashlib
import json
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
run = base / "psi-q1-01001-144-membership-v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


inputs = [
    root / "cuda/p06_psi_q1_theta19_01001_source_membership_v1.cu",
    root / "cuda/primitive_scalar_pbw_rectangular_v1.cuh",
    root / "scripts/offshell11/p06_psi_q1_theta19_01001_seeds.py",
    root / "scripts/offshell11/p06_psi_q1_theta19_01001_144_export.py",
    root / "scripts/offshell11/p06_psi_q1_theta19_01001_split.py",
    root / "scripts/offshell11/p06_psi_q1_theta19_01001_combine.py",
    root / "results/primitive_scalar_pbw_v2/device.json.bin",
    root / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin",
    base / "actual-image-psi-q1-theta19-01001-two-seeds.bin",
]
for chirality in ("plus", "minus"):
    for name in (
        "144" + chirality + "-two-copy",
        "144" + chirality + "-copy1",
        "144" + chirality + "-copy2",
        "144" + chirality + "-copy1-plus4copy2",
        "144" + chirality + "-copy1-plus5copy2",
    ):
        inputs.append(base / f"actual-image-psi-q1-theta19-01001-{name}.bin")

checks = {}
reports = {}
for chirality, weight in (("plus", [3, 1, 1, 1, 1]), ("minus", [3, 1, 1, 1, -1])):
    modes = {}
    for mode in ("normal", "replay", "memcheck", "synccheck"):
        path = run / f"{chirality}-combo-{mode}.json"
        modes[mode] = json.loads(path.read_text())
        assert modes[mode]["schema"] == "p06-psi-q1-theta19-01001-source-membership-v1"
        assert modes[mode]["passed"] and modes[mode]["target_weight"] == weight
        assert modes[mode]["matrix_cells"] == modes[mode]["matrix_checks"] == 1555174
        assert modes[mode]["membership_nonzero"] == [0, 0, 0]
        assert modes[mode]["image_nonzero"] == 2927
        assert modes[mode] == modes["normal"]
        inputs.append(path)
    for mode in ("memcheck", "synccheck"):
        path = run / f"{chirality}-combo-{mode}.log"
        assert "ERROR SUMMARY: 0 errors" in path.read_text()
        inputs.append(path)
    mutation_path = run / f"{chirality}-combo-mutation.json"
    mutation = json.loads(mutation_path.read_text())
    assert mutation["membership_nonzero"] == [0, 0, 54526]
    assert mutation["membership_first_value"][2] != 0
    inputs.append(mutation_path)
    old = [json.loads((run / f"{chirality}-copy{copy}-normal.json").read_text()) for copy in (1, 2)]
    assert all(x["membership_nonzero"] == [0, 0, 54526] for x in old)
    assert old[0]["membership_first_cell"][2] == old[1]["membership_first_cell"][2]
    assert old[0]["membership_first_value"][2] == -4 * old[1]["membership_first_value"][2]
    for copy in (1, 2):
        inputs.append(run / f"{chirality}-copy{copy}-normal.json")
    checks[chirality] = {
        "target_weight": weight,
        "source_kernel_coefficients": [1, 4],
        "source_membership_nonzero": [0, 0, 0],
        "ambient_image_nonzero": 2927,
        "individual_N_first_values": [x["membership_first_value"][2] for x in old],
        "mutation_N_nonzero": mutation["membership_nonzero"][2],
        "four_mode_report_sha256": sha(run / f"{chirality}-combo-normal.json"),
    }
    reports[chirality] = modes["normal"]

seal = {
    "schema": "p06-psi-q1-theta19-01001-source-membership-seal-v1",
    "passed": True,
    "checks": checks,
    "input_sha256": {str(path.relative_to(root)): sha(path) for path in inputs},
    "scope": "At p=z the unique two-copy 01001 source line copy1+4copy2 lies in C_plus and C_minus and has nonzero Fhat image on both transverse 144 highest vectors. Global generic-nonnull rank and family uniqueness use separate equivariance and representation arguments. No null physical or 32-charge closure claim.",
}
target = run / "seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(sha(target))
