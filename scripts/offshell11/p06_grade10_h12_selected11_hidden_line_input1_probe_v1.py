#!/usr/bin/env python3
"""Complete h12 source on the one-dimensional input-zero raw kernel."""

import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h12_selected11_full21_input0_raw_rank_v2 import (
    BASE, BASIS, CACHE, GAMMA, H14_ROWS, ROOT, read_formal, sha
)
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash
from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-probe-v1.json"


def action(input_state, prepared, pbw, inverse_pbw):
    after = defaultdict(int)
    for state, factor in right_q.right_charge_input(input_state).items():
        for output, value in fock.source_action(state, prepared).items():
            after[output] += factor * value
    after = {state: value for state, value in after.items() if value}
    return full_pbw(after, pbw, inverse_pbw)


def main():
    assert not OUT.exists()
    primary = json.loads(PRIMARY.read_text())
    cache = json.loads(CACHE.read_text())
    basis = json.loads(BASIS.read_text())
    h14 = [json.loads(path.read_text()) for path in H14_ROWS]
    assert primary["passed"] and cache["passed"] and basis["passed"]
    entries = {entry["index"]: entry for entry in cache["entries"]}
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    inverse_local = [(a, c, b, d) for a, b, c, d in local]
    pbw = fock.load_pbw()
    inverse_pbw = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse_pbw) == 65536
    formal_cache = {}
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in vector]
                        for vector in basis["branches"][sign]["remaining_full38_source_basis"]]
        rows = [[Fraction(x) for x in row] for row in
                primary["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        rows.extend([[dot([Fraction(x) for x in receipt["full38_raw_target_row"]], vector)
                      for vector in source_basis] for receipt in h14])
        assert rank(rows, 11) == 10
        kernel = nullspace(rows, 11)
        assert len(kernel) == 1
        line = [sum(kernel[0][j] * source_basis[j][i] for j in range(11))
                for i in range(38)]
        denominator = math.lcm(*(value.denominator for value in line))
        integer = [int(value * denominator) for value in line]
        common = math.gcd(*integer)
        integer = [value // common for value in integer]
        assert any(integer)
        active = [index for index in entries if integer[index]]
        assert len(active) == 9, active
        unit_numerator = defaultdict(int)
        n_support = {}
        for index in active:
            entry = entries[index]
            formal = formal_cache.setdefault(index, read_formal(entry))
            split = transform(formal, inverse_local, entry["radical_degree"])
            assert all(value % 2 == 0 for value in split.values())
            split = {mask: value // 2 for mask, value in split.items() if value}
            expanded = transform(split, local)
            divisor = 1 << (entry["formal_degree"] // 2)
            for mask, value in expanded.items():
                unit_numerator[mask] += integer[index] * value * (512 // divisor)
            n_support[str(index)] = {
                "formal": len(formal), "split": len(split), "expanded_unit": len(expanded),
                "unit_divisor": divisor,
            }
        unit_numerator = {mask: value for mask, value in unit_numerator.items() if value}
        prepared = fock.terms(sorted(unit_numerator.items()))
        outputs = {}
        for input_state in (0, 1):
            numerator = action(input_state, prepared, pbw, inverse_pbw)
            assert all(value % 512 == 0 for value in numerator.values())
            full = {state: value // 512 for state, value in numerator.items() if value}
            outputs[str(input_state)] = {
                "support": len(full),
                "all_charge_output_sha256": output_hash(full),
                "absolute_charge_histogram": dict(sorted(Counter(abs(fock.charge(state))
                                                               for state in full).items())),
                "first_nonzero_cells": [[state, value] for state, value in sorted(full.items())[:12]],
            }
            if input_state == 0:
                assert not full, (sign, sorted(full.items())[:5])
        branches[sign] = {
            "primitive_full38_source_line": integer,
            "h12_active_indices": active,
            "source_supports": n_support,
            "combined_unit_numerator_support": len(unit_numerator),
            "common_unit_denominator": 512,
            "outputs": outputs,
        }
        print(sign, active, outputs, flush=True)
    report = {
        "schema": "p06-grade10-h12-selected11-hidden-line-input1-probe-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, CACHE, BASIS, GAMMA, fock.PBW, *H14_ROWS,
                          *(ROOT / entries[index]["path"] for index in formal_cache))},
        "scope": "Complete nine-active-channel h12 source on the exact one-dimensional selected11 kernel of the eight input-zero h12 raw rows and two h14 literal raw rows. Common formal source coefficients are combined before filtered split and unit exterior transport. Tests complete unfiltered PBW output on input zero and one, all output charges. Raw target only; ambient h11/h13 correction quotient and selector exclusion remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
