#!/usr/bin/env python3
"""Complete ambient N1 highest correction rows for grade18 geometric h4 target."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_44_total768_physical_frame as frame44
import p06_selector_n1_84_left16_right84_unit_rows as wedge_api
import p06_selector_n1_84_all10_target_row as source84
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n1-all20-grade18-h4-rows.json"
ROWS = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    phase_path = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
    phases = json.loads(phase_path.read_text())["abstract_spinor_phase_from_physical"]
    sources128 = json.loads((BASE / "actual-image-selector-n1-128-all10-total768-physical-source.json").read_text())
    sources84 = json.loads((BASE / "actual-image-selector-n1-84-all10-total768-highest.json").read_text())
    sources44 = json.loads((BASE / "actual-image-selector-n1-44-right84-total768-highest.json").read_text())
    assert len(sources128["entries"]) == 10 and sources84["total_highest_lines"] == 8
    assert len(sources44["highest_seeds"]) == 2
    triples = {triple: index for index, triple in enumerate(itertools.combinations(range(9), 3))}
    pairs = metric.pair_index()
    typed_sources = []
    for item in sources128["entries"]:
        typed_sources.append(("128x128", item["seed_index"], item["free_records"], -1))
    for item in sources84["entries"]:
        kind = item["right_type"]
        for i, seed in enumerate(item["highest_seeds"]):
            records = defaultdict(complex)
            for term in seed:
                left = wedge_api.wedge_records(term["left_threeform"], triples)
                right = (wedge_api.wedge_records(term["right_vectors"], triples)
                         if kind == "84" else
                         source84.symmetric_records(term["right_vectors"], pairs))
                scalar = term["coefficient"] * phases[term["radical_spinor"]]
                for l, lv in left.items():
                    for r, rv in right.items():
                        records[(l, term["radical_spinor"], r)] += scalar * lv * rv
            typed = [[l, radical, r, *physical.gaussian(value)]
                     for (l, radical, r), value in sorted(records.items()) if value]
            typed_sources.append((f"84x{kind}", i, typed, 1))
    for i, seed in enumerate(sources44["highest_seeds"]):
        records = frame44.physical_records(seed, phases)
        typed = [[pairs[key[:2]], key[2], key[3], *value]
                 for key, value in sorted(records.items()) if key[:2] in pairs]
        typed_sources.append(("44x84", i, typed, 1))
    assert len(typed_sources) == 20
    rotor = rotor_api.load_h()
    _, inverse_join = split.read_join()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    result = []
    for unit_input, unit_output in ROWS:
        split_input = operator.inverse_phys(unit_input, rotor)
        for sector, index, records, parity in typed_sources:
            ket = operator.contract(records, split_input, inverse_join,
                                    morita_parity=parity)
            support, scale, parts = operator.image(ket, rotor, pbw, inverse_pbw)
            result.append({"sector": sector, "seed_index": index,
                           "unit_input_output": [unit_input, unit_output],
                           "typed_records": len(records),
                           "split_ket_support": len(ket),
                           "unit_ket_support": support,
                           "integer_scale": scale,
                           "Fhat_row_real_imag_scaled":
                           [part.get(unit_output, 0) for part in parts]})
        print(unit_input, sum(x["Fhat_row_real_imag_scaled"] != [0, 0]
                              for x in result[-20:]), flush=True)
    receipt = {
        "schema": "p06-selector-n1-all20-grade18-h4-rows-v1",
        "passed": True,
        "rows": list(map(list, ROWS)),
        "entries": result,
        "nonzero_entry_count_by_row": [sum(x["Fhat_row_real_imag_scaled"] != [0, 0]
                                           for x in result[20*i:20*(i+1)])
                                       for i in range(3)],
        "scope": "Complete 20-line ambient N1 highest correction image on three saved grade18 h4 target rows, under U_phys and right C_F J^-1. This tests the s times N1 h3 option only; N3 correction and full selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (phase_path, split.JOIN, pbw_api.PBW,
                          BASE / "actual-image-selector-n1-128-all10-total768-physical-source.json",
                          BASE / "actual-image-selector-n1-84-all10-total768-highest.json",
                          BASE / "actual-image-selector-n1-44-right84-total768-highest.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), receipt["nonzero_entry_count_by_row"])


if __name__ == "__main__":
    main()
