#!/usr/bin/env python3
"""Exact first-height-six source jets for the complete grade-six family."""

import json
import math
import subprocess
from pathlib import Path

from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, FORMULA, OPTIONS, EXE, bound, read, write, sha
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade6_contracted_highest_export_v1 import rank_mod

OUT = P06 / "actual-image-curvature-fourform-grade6-h6-first-jets-v1.json"
ACTIVE = (5, 6, 7, 8, 9, 10, 28, 29, 30, 31, 32, 33, 44, 45, 46, 47, 52)
D18_EXE = ROOT / "results/p06_grade12_filtered_rotor_d18"


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    formula = json.loads(FORMULA.read_text())
    assert manifest["passed"] and formula["passed"] and len(manifest["entries"]) == 56
    floors = {item["index"]: bound(item) for item in manifest["entries"]}
    assert tuple(index for index, floor in floors.items() if floor[0] == 6) == ACTIVE
    assert {height: sum(floor[0] == height for floor in floors.values())
            for height in (2, 4, 6, 8, 10, 12)} == {2: 4, 4: 9, 6: 17, 8: 9, 10: 10, 12: 7}
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (MANIFEST, FORMULA, OPTIONS, EXE, D18_EXE)}
    signs = pair_data()
    records, jets = [], []
    for index in ACTIVE:
        item = manifest["entries"][index]
        height, radical, s_order = floors[index]
        assert height == 6
        formal = formal_source(dict(item, theta_degree=item["theta"]))
        assert formal and all(mask.bit_count() == item["formal_degree"] for mask in formal)
        formal_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-common-formal-v1.bin"
        numerator_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h6-n{radical}-numerator-v1.bin"
        jet_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h6-n{radical}-jet-v1.bin"
        if formal_path.exists():
            assert read(formal_path, b"P06F14I1") == formal
        else:
            write(formal_path, b"P06F14I1", formal)
        assert not numerator_path.exists() and not jet_path.exists()
        sampled, numerator = selected_radical(formal, radical, signs, True)
        assert numerator and sampled["nonzero"] == len(numerator)
        exe = D18_EXE if item["formal_degree"] == 18 else EXE
        subprocess.run([str(exe), str(formal_path), str(OPTIONS), str(numerator_path), str(radical)],
                       check=True, capture_output=True, text=True)
        assert read(numerator_path, b"P06F14O1") == numerator
        assert all(value % 2 == 0 for value in numerator.values())
        jet = {mask: value // 2 for mask, value in numerator.items()}
        assert all((mask & 65535).bit_count() == radical and
                   mask.bit_count() == item["formal_degree"] for mask in jet)
        write(jet_path, b"P06H06J1", jet)
        jets.append(jet)
        for path in (formal_path, numerator_path, jet_path):
            bindings[str(path.relative_to(ROOT))] = sha(path)
        records.append({"index": index, "q": item["q"], "theta": item["theta"],
                        "irrep": item["irrep"], "copy": item["copy"],
                        "s_power": item["s_power"], "height_floor": height,
                        "radical_degree": radical, "radial_s_order": s_order,
                        "formal_terms": len(formal), "h6_terms": len(jet),
                        "jet_gcd": math.gcd(*jet.values()),
                        "first_cell": list(min(jet.items())),
                        "jet_payload": str(jet_path.relative_to(ROOT)),
                        "jet_payload_sha256": sha(jet_path)})
        print(index, len(formal), len(jet), flush=True)
    ranks = {str(prime): rank_mod(jets, prime) for prime in (1000000007, 2147483647)}
    assert ranks == {"1000000007": 17, "2147483647": 17}
    report = {"schema": "p06-grade6-h6-first-jets-v1", "passed": True,
              "source_channels": 56, "h6_possible_indices_after_h2_h4": list(ACTIVE),
              "actual_h6_source_rank_two_primes": ranks,
              "records": records, "input_sha256": bindings,
              "scope": "Complete corrected first-h6 source candidate enumeration and exact split jets. The h2 first jets have rank four on their four channels, so their coefficients are zero at the necessary h2 gate. The nine h4 first jets next appear at h8, not h6. This is source-side only; correction-clean target rows are a separate gate."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ranks, flush=True)


if __name__ == "__main__":
    main()
