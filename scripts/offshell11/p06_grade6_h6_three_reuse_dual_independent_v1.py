#!/usr/bin/env python3
"""Independent dual target evaluation of three grade-six h6 rows."""

import json
import subprocess
from collections import defaultdict

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write
from p06_grade6_h4_first_jets_v1 import ROOT, P06, EXE, sha

JETS = P06 / "actual-image-curvature-fourform-grade6-h6-first-jets-v1.json"
FORWARD = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
OPTIONS = P06 / "actual-image-curvature-fourform-grade6-h4-six-reuse-dual-options-v1.bin"
D18_EXE = ROOT / "results/p06_grade12_filtered_rotor_d18"
OUT = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-dual-independent-v1.json"


def main():
    assert not OUT.exists()
    jets, forward = [json.loads(path.read_text()) for path in (JETS, FORWARD)]
    assert jets["passed"] and forward["passed"]
    groups = defaultdict(list)
    for item in jets["records"]:
        path = ROOT / item["jet_payload"]
        assert sha(path) == item["jet_payload_sha256"]
        groups[(32-item["theta"], item["radical_degree"])].append(
            (item["index"], read(path, b"P06H06J1")))
    assert {key: len(value) for key, value in groups.items()} == {
        (18,6):6, (14,4):6, (10,2):4, (6,0):1}
    rows = [tuple(row) for row in forward["literal_rows"]]
    assert rows == [(54817,26898),(6169,5739),(46241,27058)]
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in rows}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            out_index = starts[index] + j
            out = states[out_index]
            if out not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if out_index == index else 0)
            if factor:
                reverse[out].append((state, factor))
    expected = {item["index"]: item["row_numerators"] for item in forward["records"]}
    records = []
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (JETS, FORWARD, OPTIONS, EXE, D18_EXE, fock.PBW)}
    for inp, out in rows:
        right = right_q.right_charge_input(inp)
        values, supports = {}, {}
        for (degree, radical), sources in sorted(groups.items()):
            functional = defaultdict(int)
            for state, right_factor in right.items():
                for intermediate, fhat_factor in reverse[out]:
                    for mask in allowed_masks(state, intermediate, degree):
                        coefficient = fock.source_action(state, fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:
                            functional[mask] += right_factor * fhat_factor * coefficient
            functional = {mask: value for mask, value in functional.items() if value}
            input_path = P06 / f"actual-image-curvature-fourform-grade6-h6-dual-{inp}-{out}-d{degree}-input-v1.bin"
            output_path = P06 / f"actual-image-curvature-fourform-grade6-h6-dual-{inp}-{out}-d{degree}-n{radical}-v1.bin"
            assert not input_path.exists() and not output_path.exists()
            write(input_path, b"P06F14I1", functional)
            exe = D18_EXE if degree == 18 else EXE
            subprocess.run([str(exe),str(input_path),str(OPTIONS),str(output_path),str(radical)],
                           check=True,capture_output=True,text=True)
            dual = read(output_path,b"P06F14O1")
            supports[f"d{degree}n{radical}"] = [len(functional),len(dual)]
            for index, source in sources:
                numerator = sum(source.get(mask,0) * coefficient
                                for mask, coefficient in dual.items())
                assert numerator == expected[index][f"{inp}:{out}"], (
                    index, inp, out, numerator, expected[index][f"{inp}:{out}"])
                values[str(index)] = numerator
            for path in (input_path,output_path):
                bindings[str(path.relative_to(ROOT))] = sha(path)
        assert len(values) == 17
        records.append({"input":inp,"output":out,"source_values":values,
                        "functional_supports":supports,
                        "fhat_reverse_row":[list(value) for value in reverse[out]]})
        print(inp,out,supports,flush=True)
    report = {"schema":"p06-grade6-h6-three-reuse-dual-independent-v1","passed":True,
              "literal_rows":[list(row) for row in rows],
              "all_51_source_cells_forward_dual_equal":True,
              "records":records,"input_sha256":bindings,
              "scope":"Independent reverse-PBW, right-Q functional and transpose-rotor calculation of all three correction-clean h6 rows on all 17 grade-six first jets. All 51 exact integer numerators match direct forward source action. Ambient correction certificates are bound separately."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
