#!/usr/bin/env python3
"""Complete triple-Morita h1 row obstruction for the grade22 four-form line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade22-all20-ambient-n1-selector-row.json"
NAMES = {
    "character": "actual-image-selector-three-factor-morita-character-audit.json",
    "character_independent": "actual-image-selector-n1-ambient-total768-independent-character.json",
    "physical128": "actual-image-selector-n1-128-all10-target-row.json",
    "physical84": "actual-image-selector-n1-84-all10-target-row.json",
    "physical44": "actual-image-selector-n1-44-both-target-row.json",
    "audit128": "actual-image-selector-n1-128-all10-row-independent-audit.json",
    "audit84": "actual-image-selector-n1-84-all10-row-independent-audit.json",
    "audit44": "actual-image-selector-n1-44-both-row-independent-audit.json",
    "target": "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json",
    "target_type": "actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {key: BASE / name for key, name in NAMES.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    char = data["character"]["levels"]["1"]
    assert data["character_independent"]["passed"]
    assert sum(sum(item["total_type768_by_right_spectator"].values())
               for item in char.values()) == 20
    assert char["128"]["total_type768_by_right_spectator"] == {
        "128": 10, "44": 0, "84": 0}
    assert char["84"]["total_type768_by_right_spectator"] == {
        "128": 0, "44": 2, "84": 6}
    assert char["44"]["total_type768_by_right_spectator"] == {
        "128": 0, "44": 0, "84": 2}
    sources = data["physical128"]["entries"] + data["physical84"]["entries"] + data["physical44"]["entries"]
    assert len(sources) == 20
    assert all(item["split_ket_support"] == 0 for item in sources)
    assert all(data["audit" + kind]["passed"] for kind in ("128", "84", "44"))
    assert data["target_type"]["passed"]
    assert data["target"]["h2_F_T_right_r"]["54817"][0] == [26898, 93265920]
    receipt = {
        "schema": "p06-grade22-all20-ambient-n1-selector-row-v1",
        "passed": True,
        "ambient_n1_total768_multiplicity": 20,
        "sector_counts": {"physical128_right128": 10,
                          "physical84_right84": 6,
                          "physical84_right44": 2,
                          "physical44_right84": 2},
        "literal_unit_input_output": [54817, 26898],
        "geometric_right_q_target_coefficient": 93265920,
        "all_20_ambient_highest_split_kets_zero_before_Fhat": True,
        "h1_correction_valuation": "h=N+2ord_s, N>=0 and ord_s>=0; h1 forces N1 and ord_s0",
        "representation_argument": "The h2 geometric target is a pure Spin9 highest type768 vector. Spin9 semisimplicity and Fhat equivariance permit projecting any ambient h1 preimage to its type768 highest component. The full 20-line highest basis has zero operator column at unit input54817, whereas the target has output26898=93265920. Therefore no ambient h1 preimage exists, independently of C_sigma or O-integral liftability.",
        "scope": "A necessary first-selector obstruction for the unique tested homogeneous grade22 strict regular-G4 constrained-source line on common A'=w1 wedge(v2 wedge v3 wedge v4). Not a universal no-go, not a cross-grade or image-only descent theorem, and not an auxiliary-field count.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in paths.values()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(sources), receipt["geometric_right_q_target_coefficient"])


if __name__ == "__main__":
    main()
