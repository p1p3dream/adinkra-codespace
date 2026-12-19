#!/usr/bin/env python3
"""Separate full sparse N6 target-weight row replay on two grade16 h7 cells."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_n1_44_left576_128_source_screen as metric_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_grade16_h7_n6_spot_independent_audit import (
    SECTORS, TARGET, ROWS, physical_values, shapes, weight, zadd, zmul, zscale)

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade16-h7-n6-full-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def selected_pbw_rows():
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    chosen = {26898: [], 5739: []}
    for index, source in enumerate(states):
        for offset in range(sizes[index]):
            output_index = starts[index] + offset
            output = states[output_index]
            if output not in chosen or abs(fock.charge(output)) != 6:
                continue
            raw = matrix[offsets[index] + offset]
            assert raw % 256 == 0
            coefficient = raw // 256 + (660 if output_index == index else 0)
            if coefficient:
                chosen[output].append([source, coefficient])
    assert chosen == {26898: [[26898, 660], [38433, -660]],
                      5739: [[5739, 660], [10647, 660]]}
    return chosen


def main():
    selected = selected_pbw_rows()
    phase = json.loads((P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())[
        "abstract_spinor_phase_from_physical"]
    flat = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(), 176),
                    dtype=np.int64).reshape(32, 32, 2)
    inverse_spin = flat[:, :, 0] + 1j*flat[:, :, 1]
    pair_index = metric_api.pair_index()
    triple_index = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    rotor = rotor_api.load_h()
    _, join = split.read_join()
    sector_shapes = {kind: shapes(kind) for kind in ("44", "84", "128")}
    radical_weights = [(sextuple, tuple(sum(spin.sw(s)[i] for s in sextuple)
                                        for i in range(4)))
                      for sextuple in itertools.combinations(range(16), 6)]
    assert len(radical_weights) == 8008

    @lru_cache(maxsize=None)
    def pv(kind, shape):
        return physical_values(kind, shape, inverse_spin, phase, pair_index, triple_index)

    output = []
    for row_number, input_state, output_state, partner, partner_sign in ROWS:
        producer_path = P06 / f"actual-image-curvature-fourform-grade16-h7-n6-indexed-row{row_number}.json"
        producer = json.loads(producer_path.read_text())
        assert producer["passed"] and producer["full_raw_target_weight_basis_zero"]
        inverse_input = inverse_api.inverse_phys(input_state, rotor)

        @lru_cache(maxsize=None)
        def selected_basis(active, radial):
            unit = adapter.physical_basis(active, radial, rotor)
            return 660*(unit.get(output_state, 0)
                        + partner_sign*unit.get(partner, 0))

        @lru_cache(maxsize=None)
        def left_row(physical_left, radial):
            total = (0, 0)
            for active, coefficient in join[physical_left].items():
                value = selected_basis(active, radial)
                if value:
                    total = zadd(total, zscale(coefficient, value))
            return total

        @lru_cache(maxsize=None)
        def right_covector(physical_right, active):
            value = join[physical_right].get(active ^ 255, (0, 0))
            return zscale(value, -1 if (active & 0xaa).bit_count() & 1 else 1)

        @lru_cache(maxsize=500000)
        def functional(radial, left, right):
            total = (0, 0)
            for (active_in, radial_in), input_coefficient in inverse_input.items():
                covector = right_covector(right, active_in)
                if covector == (0, 0):
                    continue
                for radial_out, step in wedge(radial, radial_in):
                    left_value = left_row(left, radial_out)
                    if left_value != (0, 0):
                        total = zadd(total, zscale(zmul(covector, left_value),
                                                   input_coefficient*step))
            return total

        row_sectors = []
        for kind_left, kind_right, expected in SECTORS:
            right_by_weight = defaultdict(list)
            for right_shape in sector_shapes[kind_right]:
                right_by_weight[weight(kind_right, right_shape)].append(right_shape)
            count = 0
            for left_shape in sector_shapes[kind_left]:
                left_weight = weight(kind_left, left_shape)
                left_values = pv(kind_left, left_shape)
                for radical, radial_weight in radical_weights:
                    needed = tuple(TARGET[i]-left_weight[i]-radial_weight[i]
                                   for i in range(4))
                    for right_shape in right_by_weight.get(needed, ()):
                        right_values = pv(kind_right, right_shape)
                        total = (0, 0)
                        for left, x in left_values.items():
                            for right, y in right_values.items():
                                total = zadd(total, zmul(zmul(x, y),
                                                      functional(radical, left, right)))
                        for spinor in radical:
                            total = zscale(total, phase[spinor])
                        assert total == (0, 0), (row_number, kind_left, kind_right,
                                                   count, left_shape, radical, right_shape, total)
                        count += 1
            assert count == expected
            row_sectors.append({"sector": f"{kind_left}x{kind_right}",
                                "full_raw_weight_columns_zero": count})
            print(row_number, kind_left, kind_right, count, flush=True)
        control = producer["entries"][-1]["unrestricted_physical_tensor_positive_control"]
        value = functional(tuple(control["radical_sextuple"]),
                           control["left_physical"], control["right_physical"])
        assert [str(x) for x in value] == control["exact_row"] and value != (0, 0)
        output.append({"row": row_number, "unit_input_output": [input_state, output_state],
                       "sectors": row_sectors,
                       "unrestricted_control_exact": [str(x) for x in value],
                       "producer_sha256": sha(producer_path),
                       "functional_cache": functional.cache_info()._asdict()})
    receipt = {
        "schema": "p06-grade16-h7-n6-full-independent-audit-v1",
        "passed": True,
        "selected_full_PBW_Fhat_rows": {str(key): value for key, value in selected.items()},
        "rows": output,
        "complete_raw_weight_columns_zero_per_row": 335372,
        "scope": "Separate complete 335,372-column raw target-weight scan on each of two h7 N6 rows, with independent physical tensor expansion, exact Morita covector, cached recursive W6 and full PBW selected-row support. This is an ambient zero-row proof before C_sigma or lattice restrictions; remaining lower h6 correction sectors and source target determinants are bound in separate receipts.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (physical.JOIN, split.JOIN, fock.PBW,
                                      P06 / "actual-image-selector-n6-radial-wedge-independent-audit.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
