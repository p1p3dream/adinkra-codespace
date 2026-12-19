#!/usr/bin/env python3
"""Independent two-rotor adjoint check for the grade-ten h6 row 0 to 578."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
import subprocess

from p06_grade14_h8_q1_dual_target_probe import read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OLD = P06 / "actual-image-curvature-fourform-grade10-h6-primitive-row-0-578-preflight.json"
SOURCES = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
UNIT_DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-input-0-578.bin"
SPLIT_DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-n6-0-578.bin"
FORWARD = P06 / "actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin"
INVERSE = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json"
INTERMEDIATE = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-formal-input-v1.bin"
FORMAL_DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-formal-v1.bin"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists() and not INTERMEDIATE.exists() and not FORMAL_DUAL.exists()
    old = json.loads(OLD.read_text())
    source = json.loads(SOURCES.read_text())
    assert old["passed"] and source["passed"] and len(source["entries"]) == 4
    for path in (UNIT_DUAL, SPLIT_DUAL, FORWARD, INVERSE, EXE):
        assert path.exists()
    assert sha(UNIT_DUAL) == old["input_sha256"][str(UNIT_DUAL.relative_to(ROOT))]
    assert sha(SPLIT_DUAL) == old["input_sha256"][str(SPLIT_DUAL.relative_to(ROOT))]
    # The archived first adjoint stage is H^T from unit to N6 split.
    unit = read(UNIT_DUAL, b"P06F14I1")
    split = read(SPLIT_DUAL, b"P06F14O1")
    assert len(unit) == old["dual_formal_support"] == len(split) == 924
    write(INTERMEDIATE, b"P06F14I1", split)
    run = subprocess.run([str(EXE), str(INTERMEDIATE), str(INVERSE), str(FORMAL_DUAL), "-1"],
                         check=True, capture_output=True, text=True)
    formal_dual = read(FORMAL_DUAL, b"P06F14O1")
    rows = []
    for item, stale in zip(source["entries"], old["entries"]):
        path = ROOT / item["payload"]
        assert sha(path) == item["payload_sha256"]
        theta = reconstruct(read(path, b"P06PSGH1"), 16, -1)
        for root in (2, 1, 0):
            theta = source_step(theta, root, False)
        formal = formal_from_theta(theta, 16)
        numerator = sum(value * formal_dual.get(mask, 0) for mask, value in formal.items())
        assert numerator % 512 == 0
        rows.append({"name": item["name"], "formal_support": len(formal),
                     "two_rotor_raw_target_value": numerator // 512,
                     "old_one_rotor_claim": stale["raw_target_value"]})
        print(item["name"], numerator // 512, flush=True)
    assert rows[0]["two_rotor_raw_target_value"] == 324403200
    assert rows[0]["old_one_rotor_claim"] == 0
    result = {"schema": "p06-grade10-h6-two-rotor-dual-independent-v1", "passed": True,
              "row": [0, 578], "unit_dual_support": len(unit), "split_dual_support": len(split),
              "formal_dual_support": len(formal_dual), "second_adjoint_run": run.stdout.strip(),
              "rows": rows,
              "reason_old_claim_invalid": "The old one-rotor dual was paired with the formal source without the inverse-transpose second stage. The primal has formal to N6 split and split to unit rotors.",
              "normalization": "Common A-prime factor 1/2 and degree-sixteen forward-unit factor 1/256, hence two-rotor numerator /512.",
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                               (OLD, SOURCES, UNIT_DUAL, SPLIT_DUAL, FORWARD, INVERSE, EXE,
                                INTERMEDIATE, FORMAL_DUAL)},
              "scope": "One literal h6 raw full-PBW target row on four primitive q3 sources. Ambient h5 correction and selected residual rank remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
