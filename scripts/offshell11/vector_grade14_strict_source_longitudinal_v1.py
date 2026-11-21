#!/usr/bin/env python3
"""Exact first longitudinal v1 transfer on two valid type16 N2 source maps."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import weyl

OUT = ROOT / "results/direct_splitting_grade14_strict_longitudinal_v1_20261031/receipt.json"


def longitudinal_l(t):
    payload = json.loads(cd.SERIES.read_text())
    if payload["order_in_s"] != 0:
        raise AssertionError("longitudinal series order")
    words = {}
    for mask, numerator, denominator in payload["columns"][1]["target"]:
        integer = Fraction(130 * numerator, denominator)
        if integer.denominator != 1:
            raise AssertionError("longitudinal Weyl denominator")
        transformed, sign = cd.transform_mask(mask, t)
        for word, degree, coefficient in weyl(transformed):
            if degree:
                continue
            if word & 0xFFFF:
                raise AssertionError("v1 L0 radical support")
            active = word >> 16
            words[active] = words.get(active, 0) + int(integer) * sign * coefficient
    return {key: value for key, value in words.items() if value}


def active_word(mask, state):
    step, output = cd.active_word(mask, state)
    if output.bit_count() & 1:
        step = -step  # cancel the one-radical Pi used by the shared helper
    return step, output


def apply_l(v, words):
    out = {}
    for (fock, radical), value in ((divmod(key, 256), z) for key, z in v.items()):
        for mask, coefficient in words.items():
            step, target = active_word(mask, fock)
            if not step:
                continue
            key = (target << 8) | radical
            old = out.get(key, (0, 0))
            out[key] = (old[0] + coefficient * step * value[0],
                        old[1] + coefficient * step * value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def first_rank_two(vectors):
    a, b = vectors
    keys = sorted(set(a) | set(b))
    for i, x in enumerate(keys):
        for y in keys[i + 1:]:
            det = raw.zadd(raw.zmul(a.get(x, (0, 0)), b.get(y, (0, 0))),
                           tuple(-z for z in raw.zmul(a.get(y, (0, 0)), b.get(x, (0, 0)))))
            if det != (0, 0):
                return [x >> 8, x & 255, y >> 8, y & 255, *det]
    return None


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    transverse_l = cd.read_l(t)
    _, inverse_columns = cd.read_join()
    channels = raw.source_channels(t)
    n2 = [high.act_channel(channel, 44, transverse_l, inverse_columns)
          for channel in channels]
    v1 = longitudinal_l(t)
    # The odd active Fock half is precisely the physical 128 under the pinned
    # Fock join. Check that statement on every physical basis column, then
    # test the entire odd half, not only the two sample N2 intertwiners.
    odd_physical_columns = 0
    for column in inverse_columns[128:]:
        if not column or any((state.bit_count() & 1) != 1 for state in column):
            raise AssertionError("physical 128 not entirely odd in active Fock frame")
        odd_physical_columns += 1
    if any((key >> 8).bit_count() % 2 != 1 for source in n2 for key in source):
        raise AssertionError("sample type16 N2 source not in odd active half")
    odd_zero_checks = 0
    even_nonzero = 0
    for state in range(256):
        column = apply_l({state << 8: (1, 0)}, v1)
        if state.bit_count() & 1:
            if column:
                raise AssertionError(f"v1 L0 does not annihilate odd state {state}")
            odd_zero_checks += 1
        elif column:
            even_nonzero += 1
    if odd_zero_checks != 128 or not even_nonzero:
        raise AssertionError("v1 parity-sector control")
    # A single changed coefficient must break the odd-half zero; otherwise
    # the full-sector check could be vacuous because of an evaluation bug.
    mutated = dict(v1)
    mutation_mask = next(iter(mutated))
    mutated[mutation_mask] += 1
    mutation_detected = any(apply_l({state << 8: (1, 0)}, mutated)
                            for state in range(256) if state.bit_count() & 1)
    if not mutation_detected:
        raise AssertionError("longitudinal coefficient mutation undetected")
    projected = [high.project6(apply_l(source, v1)) for source in n2]
    minor = first_rank_two(projected)
    result = {
        "schema": "direct-splitting-grade14-strict-longitudinal-v1-first-gate-v1",
        "passed": True,
        "source_spinor": 0,
        "third_fock_column": 7,
        "s0_v1_PBW_terms": len(v1),
        "physical_128_join_columns_odd": odd_physical_columns,
        "all_odd_active_basis_zero_checks": odd_zero_checks,
        "even_active_basis_nonzero_columns": even_nonzero,
        "single_coefficient_mutation_detected": mutation_detected,
        "transverse_N2_source_support": [len(x) for x in n2],
        "longitudinal_unprojected_output_support": [len(apply_l(source, v1)) for source in n2],
        "longitudinal_high_output_support": [len(x) for x in projected],
        "rank_two_minor": minor,
        "boundary": "At s0, L_v1 annihilates the entire odd physical 128, hence the full Spin9 type16 N2 block by central parity. This is a leading-fiber statement; it does not establish the saturated DVR image or an off-shell quotient.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "high_support": [len(x) for x in projected],
                      "rank_two": minor is not None,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
