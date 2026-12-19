#!/usr/bin/env python3
"""Lorentz-generator canaries for every selected W1408 source Hom basis map."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from direct_p04_w1408_raw_source_hom_span_v1 import gate, source
from direct_p04_w320_mixed_constant_source_basis_v1 import input_action
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import G
from p04_new_fermion1408_return_variance_v2 import act_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
OUT = BASE / "w1408_raw_source_covariance_v1.json"
INPUT = {
    "form1": 1, "form2": 0, "form3": 45, "hook1": 1,
    "hook2": gate.INDEX["hook2"].index((0, (1, 2))),
    "hook3": gate.INDEX["hook3"].index((0, (1, 2, 3))),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def covariance(name, index, charge, momentum, order, generator):
    left = act_w(source(name, [(index, 1)], charge, order, momentum), generator)
    right = defaultdict(int)
    target, factor = spin_action(G, *generator, charge)
    for key, value in source(name, [(index, 1)], target,
                             order, momentum).items():
        right[key] += factor * value
    for target, factor in input_action(name, index, *generator):
        for key, value in source(name, [(target, 1)], charge,
                                 order, momentum).items():
            right[key] += factor * value
    if "p" in order:
        for target, factor in vector_action(*generator, momentum, False):
            for key, value in source(name, [(index, 1)], charge,
                                     order, target).items():
                right[key] += factor * value
    return left == {key: value for key, value in right.items() if value}


def main():
    assert not OUT.exists()
    span = json.loads(SPAN.read_text())
    assert span["passed"]
    checks = {}
    total = 0
    basis_maps = 0
    for name in INPUT:
        for degree in (0, 1):
            item = span["per_type_exact_minors"].get(f"{name}:degree{degree}")
            if item is None:
                continue
            count = 0
            for pivot in item["pivot_columns"]:
                order = tuple(item["raw_orders"][pivot])
                basis_maps += 1
                for generator in itertools.combinations(range(11), 2):
                    for charge in (0, 17):
                        assert covariance(name, INPUT[name], charge, 0,
                                          order, generator), (
                                              name, degree, order, charge, generator)
                        count += 1
            checks[f"{name}:degree{degree}"] = count
            total += count
    assert basis_maps == 18 and total == 18 * 55 * 2
    report = {
        "schema": "direct-p04-w1408-raw-source-covariance-v1",
        "passed": True,
        "source_Hom_basis_maps_checked": basis_maps,
        "all55_two_charge_checks": total,
        "per_type_degree_checks": checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, Path(__file__))},
        "scope": "Selected exact basis source tensors from every W1408 constant and momentum-linear auxiliary Hom pass typed Spin(11) generator checks at two charges. This is a convention canary, not a substitute for the exact Hom spanning minors or a full gauge/closure proof.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), total)


if __name__ == "__main__":
    main()
