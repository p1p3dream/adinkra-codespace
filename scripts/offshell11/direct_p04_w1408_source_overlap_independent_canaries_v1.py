#!/usr/bin/env python3
"""Independent direct-source canaries for the W1408 old-overlap kernels."""

import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis, source
from direct_p04_w1408_source_old_overlap_kernel_v1 import (
    KERNEL, check_overlap,
)
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
FULL = BASE / "w1408_source_old_overlap_kernel_v1.json"
OUT = BASE / "w1408_source_overlap_independent_canaries_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    span = json.loads(SPAN.read_text())
    full = json.loads(FULL.read_text())
    assert span["passed"] and full["passed"]
    columns = basis_columns(span)
    rng = random.Random(20261101)
    checked = {}
    first_nonzero = None
    for name, coefficients in KERNEL.items():
        orders = [order for source_name, copy, order, mode in columns
                  if source_name == name and copy == 0 and mode == 0]
        n = len(gate.INDEX[name])
        samples = [(0, 0), (n - 1, 31)] + [
            (rng.randrange(n), rng.randrange(32)) for _ in range(14)]
        count = 0
        for index, charge in samples:
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name in ("hook2", "hook3") else [(index, 1)])
            w = defaultdict(int)
            for coefficient, order in zip(coefficients, orders):
                if not coefficient:
                    continue
                for key, value in source(name, terms, charge, order).items():
                    w[key] += coefficient * value
            w = {key: value for key, value in w.items() if value}
            valid, defect = check_overlap(w)
            assert valid, (name, index, charge, defect)
            if w and first_nonzero is None:
                first_nonzero = [name, index, charge, len(w)]
            count += 1
        checked[name] = count
    assert all(count == 16 for count in checked.values())
    assert first_nonzero is not None
    report = {
        "schema": "direct-p04-w1408-source-overlap-independent-canaries-v1",
        "passed": True,
        "direct_source_samples_per_type": checked,
        "first_nonzero_image": first_nonzero,
        "source_producer": "direct_p04_w1408_raw_source_hom_span_v1.source, distinct from the vectorized full-sweep producer",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, FULL, Path(__file__))},
        "scope": "Ninety-six deterministic direct-source canaries for the six old-overlap source kernels. The full 86,944-input result is in the separate vectorized receipt.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked)


if __name__ == "__main__":
    main()
