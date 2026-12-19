#!/usr/bin/env python3
"""Bind independent and generic full-output grade10 h14 source streams."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GENERIC = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-full-output-stream-v1.json"
FACTORIZED = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-full-output-v1.json"
ROTOR = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-all-charge-crosscheck-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    generic, factorized, rotor = [json.loads(path.read_text()) for path in (GENERIC, FACTORIZED, ROTOR)]
    assert generic["passed"] and factorized["passed"] and rotor["passed"]
    assert generic["source_index"] == factorized["source_index"] == rotor["source_index"] == 4
    assert generic["unit_support"] == rotor["unit_support"] == 1363248
    assert generic["unit_payload_sha256"] == rotor["unit_payload_sha256"]
    unit_path = ROOT / rotor["unit_payload"]
    assert sha(unit_path) == generic["unit_payload_sha256"]
    assert generic["sampled_inputs"] == factorized["sampled_inputs"]
    entries = []
    for first, second in zip(generic["entries"], factorized["entries"]):
        assert first["input"] == second["input"]
        for key in ("right_q", "after_t_nonzero", "all_output_nonzero",
                    "all_output_sha256", "absolute_charge_histogram", "largest_output_cells"):
            assert first[key] == second[key], (first["input"], key)
        entries.append({"input": first["input"], "all_output_nonzero": first["all_output_nonzero"],
                        "all_output_sha256": first["all_output_sha256"],
                        "absolute_charge_histogram": first["absolute_charge_histogram"]})
    report = {
        "schema": "p06-grade10-h14-idx4-all-charge-crosscheck-v1",
        "passed": True,
        "source_index": 4,
        "split_support": rotor["split_support"],
        "unit_support": rotor["unit_support"],
        "byte_identical_unit_sha256": generic["unit_payload_sha256"],
        "entries": entries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (GENERIC, FACTORIZED, ROTOR, unit_path)},
        "scope": "Two independent exact exterior rotor implementations give byte-identical unit source and identical unfiltered all-output-charge Fhat*T*right-Q streams on five literal inputs. This is one source channel only, not an all-input selected11 target rank or ambient correction quotient.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
