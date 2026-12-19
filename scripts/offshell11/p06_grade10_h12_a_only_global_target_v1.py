#!/usr/bin/env python3
"""All-input raw target test for the isolated grade-ten h12 source line."""

import hashlib
import json
import math
import struct
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRE = BASE / "actual-image-curvature-fourform-grade10-h12-source-guided-preflight-v1.json"
G14 = BASE / "actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json"
OPT = BASE / "actual-image-curvature-fourform-grade14-h6-forward-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-global-target-v1.json"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-unit-v1.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] in (b"P06H14J1", b"P06F14O1")
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def write(path, magic, cells):
    path.write_bytes(magic + struct.pack("<I", len(cells)) + b"".join(
        struct.pack("<Iq", mask, value) for mask, value in sorted(cells.items())))


def raw_image(inp, prepared, pbw, inverse):
    after = {}
    for state, factor in right_q.right_charge_input(inp).items():
        for out, value in fock.source_action(state, prepared).items():
            after[out] = after.get(out, 0) + factor * value
    after = {key: value for key, value in after.items() if value}
    image, _ = right_q.left_f_after_t(after, pbw, inverse)
    return after, image


def main():
    pre, jets = json.loads(PRE.read_text()), json.loads(G14.read_text())
    assert pre["passed"] and jets["passed"]
    assert [x["name"] for x in jets["entries"]] == [
        "q2-theta18-00010", "q2-theta18-00010-copy1", "q2-theta18-10100",
        "q4-theta22-00010", "q6-theta26-00010", "q8-theta30-00010",
    ]
    plus = [Fraction(x) for x in pre["branches"]["plus"]["A_only_source_line_coordinates"]]
    minus = [Fraction(x) for x in pre["branches"]["minus"]["A_only_source_line_coordinates"]]
    assert plus == minus
    denominator = math.lcm(*(x.denominator for x in plus)) * 8
    g10 = [int(x * denominator) for x in plus]
    assert g10[1] % -8 == 0
    g14 = [g10[1] // -8, g10[0], g10[2], g10[3], g10[4], g10[5]]
    assert g14 == [-2250, 0, 0, 81000, -3564000, 432432000]
    combined_unit = {}
    separate = []
    q8_unit = {}
    with tempfile.TemporaryDirectory(prefix="p06-g10-h12-") as temp:
        work = Path(temp)
        for j, (coef, entry) in enumerate(zip(g14, jets["entries"])):
            if not coef:
                continue
            path = ROOT / entry["payload"]
            assert sha(path) == entry["payload_sha256"]
            split = read(path)
            assert len(split) == entry["split_h10_terms"]
            degree = entry["formal_degree"]
            assert all(mask.bit_count() == degree for mask in split)
            scaled = {mask: coef * value for mask, value in split.items()}
            source = work / f"split-{j}.bin"
            numerator = work / f"unit-{j}.bin"
            write(source, b"P06H14J1", scaled)
            run = subprocess.run([str(EXE), str(source), str(OPT), str(numerator), "-1"],
                                 text=True, capture_output=True, check=True)
            expanded = read(numerator)
            scale = 1 << (degree // 2)
            assert all(value % scale == 0 for value in expanded.values())
            unit = {mask: value // scale for mask, value in expanded.items()}
            for mask, value in unit.items():
                combined_unit[mask] = combined_unit.get(mask, 0) + value
            if j == 5:
                assert coef != 0
                q8_unit = {mask: value // coef for mask, value in unit.items()}
                assert all(value % coef == 0 for value in unit.values())
            separate.append({"name": entry["name"], "split_support": len(split),
                             "unit_support": len(unit), "source_degree": degree,
                             "radical_degree": entry["radical_degree"],
                             "coefficient": coef, "forward_run": run.stdout.strip(),
                             "split_sha256": sha(path)})
    combined_unit = {mask: value for mask, value in combined_unit.items() if value}
    assert len(combined_unit) == 16384
    write(UNIT, b"P06F14O1", combined_unit)
    prepared = fock.terms(sorted(combined_unit.items()))
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    after_count = 0
    max_after_support = 0
    for inp in range(1 << 16):
        after, image = raw_image(inp, prepared, pbw, inverse)
        if after:
            after_count += 1
            max_after_support = max(max_after_support, len(after))
        assert not image, (inp, image)
        if inp % 8192 == 8191:
            print("scanned", inp + 1, flush=True)
    mutated = dict(combined_unit)
    for mask, value in q8_unit.items():
        mutated[mask] = mutated.get(mask, 0) + value
    mutation_prepared = fock.terms(sorted((m, v) for m, v in mutated.items() if v))
    _, image = raw_image(2452, mutation_prepared, pbw, inverse)
    assert image.get(1641) == -5280
    receipt = {
        "schema": "p06-grade10-h12-a-only-global-raw-target-v1",
        "passed": True,
        "source_line_denominator": denominator,
        "g14_source_coefficients": g14,
        "separate_source_blocks": separate,
        "combined_split_support": sum(x["split_support"] for x in separate),
        "combined_unit_support": len(combined_unit),
        "combined_unit_sha256": sha(UNIT),
        "all_fock_inputs_scanned": 1 << 16,
        "after_T_nonzero_input_count": after_count,
        "max_after_T_support": max_after_support,
        "Fhat_T_rightQ_nonzero_input_count": 0,
        "mutation_canary": {"change": "g14 q8 coefficient +1", "input": 2452,
                            "output": 1641, "observed_value": image[1641]},
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (PRE, G14, OPT, EXE, fock.GAMMA, fock.PBW)},
        "scope": "Exact all-input raw h12 target identity on one nonnull image-bearing source line inside an explicit h10-satisfying 10D subspace. Its split and unit source jets are nonzero. This does not prove selector survival, ambient h11 compatibility, or any identity on the other nine source directions.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
