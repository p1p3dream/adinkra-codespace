#!/usr/bin/env python3
"""Nonzero physical form2 witness for the gauge-null W1408 pair relation."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_a3_return_inventory_v1 import returns
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
GAUGE = BASE / "w1408_pair_relation_spatial_gauge_binder_v1.json"
OUT = BASE / "w1408_pair_form2_copy1_physical_witness_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    span, gauge = [json.loads(path.read_text()) for path in (SPAN, GAUGE)]
    assert span["passed"] and gauge["passed"]
    assert gauge["unique_spatial_gauge_null_relation"] == ["form2", 1]
    columns = basis_columns(span)
    constant = [order for name, copy, order, mode in columns
                if name == "form2" and copy == 1 and mode == 1]
    linear = [order for name, copy, order, mode in columns
              if name == "form2" and copy == 1 and mode == 0]
    assert len(constant) == 1
    matched = linear[MATCH["form2"]]
    first = None
    nonzero = 0
    max_absolute = 0
    for index in range(55):
        for charge in range(32):
            pair_source = source("form2", [(index, 1)], charge, constant[0])
            linear_source = source("form2", [(index, 1)], charge, matched)
            paired = Fraction(180) * returns(pair_source, 0)[1]
            direct = Fraction(180) * returns(linear_source, 0)[0]
            assert paired.denominator == direct.denominator == 1
            difference = int(paired - direct)
            nonzero += difference != 0
            max_absolute = max(max_absolute, abs(difference))
            if difference and first is None:
                first = {"form2_basis_index": index,
                         "source_charge": charge,
                         "pair_return_scaled_180": int(paired),
                         "matched_constant_return_scaled_180": int(direct),
                         "difference_scaled_180": difference}
    assert first is not None and nonzero == 10
    report = {
        "schema": "direct-p04-w1408-pair-form2-copy1-physical-witness-v1",
        "passed": True,
        "physical_form2_generator_charge_rows_checked": 1760,
        "nonzero_selected_output_rows": nonzero,
        "max_absolute_scaled_180": max_absolute,
        "first_nonzero_witness": first,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, GAUGE, Path(__file__))},
        "scope": "The gauge-null form2-copy1 two-copy pair relation is nonzero on physical auxiliary inputs at spatial old-A3 output (3,4,5), charge0. This does not prove that the image is new modulo old BF; the prior first-jet quotient theorem puts it in the old-BF image at p=e0, nor does it establish full off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), first, nonzero)


if __name__ == "__main__":
    main()
