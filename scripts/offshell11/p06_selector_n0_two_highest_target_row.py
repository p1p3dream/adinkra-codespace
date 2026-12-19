#!/usr/bin/env python3
"""Ambient N0 total768 correction rows for grade20 K2 first selector gate."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n0-total768-highest-physical-sources.json"
CHARACTER = BASE / "actual-image-selector-n0-ambient-total768-independent-character.json"
TARGET = BASE / "actual-image-curvature-fourform-grade20-common-parameter-selector.json"
OUT = BASE / "actual-image-selector-n0-two-highest-target-row.json"
UNIT_INPUT, UNIT_OUTPUT = 54817, 31638


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def contract(records, split_input, inverse_join):
    by_right = defaultdict(list)
    for left, right, real, imaginary in records:
        assert 0 <= left < 256 and 0 <= right < 256
        by_right[right].append((left, (real, imaginary)))
    output = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for (right_active, radial), scalar in split_input.items():
        charge_sign = -1 if (right_active & 0xaa).bit_count() & 1 else 1
        for right, terms in by_right.items():
            coefficient = inverse_join[right].get(right_active ^ 255)
            if coefficient is None:
                continue
            factor = tuple(charge_sign * part for part in coefficient)
            for left, value in terms:
                product = multiply(value, factor)
                for target_active, left_value in inverse_join[left].items():
                    target = (target_active << 8) | radial
                    term = multiply(product, left_value)
                    old = output[target]
                    output[target] = (old[0] + scalar * term[0],
                                      old[1] + scalar * term[1])
    return {key: value for key, value in output.items() if value != (0, 0)}


def main():
    data = json.loads(SOURCE.read_text())
    assert data["passed"] and len(data["entries"]) == 2
    assert json.loads(CHARACTER.read_text())["passed"]
    target = json.loads(TARGET.read_text())
    assert target["h1_K2_type768_canary"] == [54817, 31638, 302016000]
    rotor = raw.load_h()
    split_input = operator.inverse_phys(UNIT_INPUT, rotor)
    _, inverse_join = split.read_join()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    entries = []
    for item in data["entries"]:
        records = item["typed_free_records"]
        assert all(0 <= row[0] < 256 and 0 <= row[1] < 256 for row in records)
        ket = contract(records, split_input, inverse_join)
        unit_support, scale, image = operator.image(ket, rotor, pbw, inverse_pbw)
        control = None
        for _, right, _, _ in records:
            for label in inverse_join[right]:
                active = label ^ 255
                trial = contract(records, {(active, 0): Fraction(1)}, inverse_join)
                if trial:
                    control = [active, 0, len(trial)]
                    break
            if control:
                break
        assert control is not None
        entries.append({"sector": item["sector"],
                        "typed_free_records": len(records),
                        "positive_split_control": control,
                        "split_ket_support": len(ket),
                        "unit_ket_support": unit_support,
                        "integer_scale": scale,
                        "Fhat_support_real_imag": [len(part) for part in image],
                        "selected_row_real_imag_scaled":
                        [part.get(UNIT_OUTPUT, 0) for part in image]})
        print(item["sector"], entries[-1], flush=True)
    receipt = {
        "schema": "p06-selector-n0-two-highest-target-row-v1",
        "passed": True,
        "unit_input_output": [UNIT_INPUT, UNIT_OUTPUT],
        "geometric_K2_target_coefficient": 302016000,
        "entries": entries,
        "scope": "Two ambient N0 highest type768 correction rows against grade20 K2 h1 target. Strict source membership, null-DVR liftability and other grade20 directions remain separate until a complete proof audit.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, CHARACTER, TARGET, split.JOIN,
                                      pbw_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
