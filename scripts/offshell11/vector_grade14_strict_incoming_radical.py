#!/usr/bin/env python3
"""Exact incoming right-radical scalar coefficient on the strict leading 16."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_w1_n2_s1 as prior
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_incoming_radical_20261031/receipt.json"
SOURCE_COVARIANCE = ROOT / "results/direct_splitting_grade14_dual_source_covariance_independent_audit_20261031/receipt.json"
CHARGE_BRIDGE = ROOT / "results/direct_splitting_grade14_charge_dual_independent_audit_20261031/receipt.json"
SCALAR_N3 = ROOT / "results/direct_splitting_grade14_longitudinal_scalar_20261031/receipt.json"
SCALAR_RETENTION = ROOT / "results/direct_splitting_grade14_transverse_scalar_charge_dual_20261031/receipt.json"
TARGETS = ((137, 44, 128), (136, 44, 129), (136, 45, 128), (129, 127, 128))


def zsub(a, b):
    return a[0] - b[0], a[1] - b[1]


def incoming_symbol(l, inverse, t):
    _, h = raw.read_gamma_maps()
    if any((t[a][0], t[a][1] * sign) != (alpha, 1)
           for alpha, (a, sign) in enumerate(h)):
        raise AssertionError("spinor-charge invariant pairing after T")
    out = {}
    alpha_zero = {}
    wrong_double_h = {}
    source_support = []
    for alpha in range(16):
        # The original D label is contragredient to the source spinor, so
        # its invariant contraction is delta_(old D,alpha). Transport that
        # old D label through T. H is used inside X to lower a separate
        # tensor index and must not be applied again at this contraction.
        charge, charge_sign = t[alpha]
        x4, x2 = raw.source_channels(t, alpha)
        y4 = prior.source_symbol(x4, l, inverse)
        y2 = prior.source_symbol(x2, l, inverse)
        source_support.append((len(y4), len(y2)))
        for key in set(y4) | set(y2):
            value = zsub(y4.get(key, (0, 0)), y2.get(key, (0, 0)))
            if value == (0, 0):
                continue
            state, radical = key
            # Negative convention control: inserting H again gives alpha as
            # the transported charge index and is not the invariant delta
            # between source spinor and original dual D label.
            if not radical & (1 << alpha):
                wrong_sign = -1 if (radical >> (alpha + 1)).bit_count() & 1 else 1
                wrong_target = (state, radical | (1 << alpha))
                wrong_double_h[wrong_target] = raw.zadd(
                    wrong_double_h.get(wrong_target, (0, 0)),
                    (wrong_sign * value[0], wrong_sign * value[1]))
            if radical & (1 << charge):
                continue
            # This is the RAW right wedge. The actual Q_d=-alpha(x)d has
            # one additional minus on an even-radical PBW symbol after
            # moving d past the odd active word into radical-first order.
            sign = charge_sign * (-1 if (radical >> (charge + 1)).bit_count() & 1 else 1)
            target = (state, radical | (1 << charge))
            old = out.get(target, (0, 0))
            contribution = (sign * value[0], sign * value[1])
            out[target] = raw.zadd(old, contribution)
            if alpha == 0:
                alpha_zero[target] = raw.zadd(alpha_zero.get(target, (0, 0)), contribution)
    return ({key: value for key, value in out.items() if value != (0, 0)},
            source_support,
            {key: value for key, value in alpha_zero.items() if value != (0, 0)},
            {key: value for key, value in wrong_double_h.items() if value != (0, 0)})


def physical_coordinate(symbol, target, rows, cols):
    physical_a, physical_b, physical_c = target
    active_row, radical_row, radical_col = rows[physical_a], rows[physical_b], cols[physical_c]

    @lru_cache(maxsize=None)
    def radial(mask):
        a, b, c = [i for i in range(16) if mask & (1 << i)]
        total = (0, 0)
        for state, right in radical_col.items():
            for output, factor in cd.radial_w3(a, b, c, state).items():
                left = radical_row.get(output)
                if left is not None:
                    total = raw.zadd(total, raw.zmul(raw.zmul(left, right), (factor, 0)))
        return total

    result = (0, 0)
    for (state, mask), value in symbol.items():
        left = active_row.get(state)
        if left is not None:
            result = raw.zadd(result, raw.zmul(raw.zmul(left, value), radial(mask)))
    return result


def b_coordinate(target):
    qn = cd.QN.read_bytes()
    if qn[:8] != b"SC14QN01":
        raise AssertionError("scalar14 tensor magic")
    sizes = [85184, 310464, 592704, 720896, 1376256, 1376256]
    mode4 = 7032 + 4 * sum(sizes[:4])
    p4 = memoryview(qn)[mode4:mode4 + 4 * sizes[4]].cast("i")
    p5 = memoryview(qn)[mode4 + 4 * sizes[4]:mode4 + 8 * sizes[4]].cast("i")
    join = cd.JOIN.read_bytes()
    i18_offset = 8 + 168 + 1024 * 16 + 2 * 65536 * 16 + 65536 * 4
    i18 = memoryview(join)[i18_offset:i18_offset + 65536 * 4].cast("i")
    b = json.loads(cd.IMAGE.read_text())["preimage_num"]
    a, physical_b, c = target
    j, k = physical_b - 44, c - 128
    cov = [b[10] * p4[(j * 128 + x) * 128 + k]
           + b[11] * p5[(j * 128 + x) * 128 + k] for x in range(128)]
    numerator = sum(i18[a * 256 + 128 + x] * cov[x] for x in range(128))
    if numerator % 18:
        raise AssertionError("scalar physical variance")
    return numerator // 18


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA), (cd.QN, cd.QN_SHA),
                         (cd.IMAGE, cd.IMAGE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    for path, digest in ((SOURCE_COVARIANCE, "ee26a69ef8cc80e5c4d453a5b381c1f18cda6df190a4fa40b223e73fc184f8b7"),
                         (CHARGE_BRIDGE, "611c5fa0245930e974b72c4bb8feae45cd4d54a2a04ddd2c3e434068348ad66f"),
                         (SCALAR_N3, "facb266eee40cf075c850532bebdf5a70f73480f8eccca03ac0ada72dab7d7e6"),
                         (SCALAR_RETENTION, "21d1cfffbe5d03b11d631580b1220a24f2f60b5217329fb9cf3fa91e32a90d45")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"invariance or scalar N3 drift {path}")
    if json.loads(SCALAR_N3.read_text())["N3_rank_mod_both_primes"] != 13:
        raise AssertionError("scalar N3 uniqueness")
    scalar_data = json.loads(cd.IMAGE.read_text())
    b = scalar_data["preimage_num"]
    v3 = next(item for item in scalar_data["degree_projections"] if item["degree"] == 3)
    if sum(x * y for x, y in zip(v3["v_num"], b)) != 16 * v3["v_den"]:
        raise AssertionError("Fhat v3 fails on scalar b")
    if json.loads(SCALAR_RETENTION.read_text())["leading_scalar_ratio_to_b"] != "99/8":
        raise AssertionError("retained scalar unit drift")
    t = cd.charge_dual()
    l = cd.read_l(t)
    rows, inverse = cd.read_join()
    symbol, supports, alpha_zero, wrong_double_h = incoming_symbol(l, inverse, t)
    coords = [physical_coordinate(symbol, target, rows, inverse) for target in TARGETS]
    wrong_coords = [physical_coordinate(wrong_double_h, target, rows, inverse)
                    for target in TARGETS]
    expected = [b_coordinate(target) for target in TARGETS]
    if expected != [48, -48, -48, 48]:
        raise AssertionError("scalar reference coordinates")
    ratios = []
    for value, b in zip(coords, expected):
        if value[1] or value[0] % b:
            ratios.append((value[0], value[1], b))
        else:
            ratios.append(value[0] // b)
    mutant = dict(symbol)
    for key, value in alpha_zero.items():
        new = zsub(mutant.get(key, (0, 0)), (2 * value[0], 2 * value[1]))
        if new == (0, 0):
            mutant.pop(key, None)
        else:
            mutant[key] = new
    mutant_coordinate = physical_coordinate(mutant, TARGETS[0], rows, inverse)
    if mutant_coordinate == coords[0]:
        raise AssertionError("spinor-contraction mutation undetected")
    if ratios != [-118609920] * 4:
        raise AssertionError("incoming four-coordinate scalar proportionality")
    wrong_ratios = [Fraction(value[0], b) if not value[1] else None
                    for value, b in zip(wrong_coords, expected)]
    if len(set(wrong_ratios)) == 1:
        raise AssertionError("wrong H*T contraction unexpectedly scalar")
    raw_wedge = Fraction(ratios[0], 130 * 192 * 192)
    incoming = -raw_wedge
    retained = Fraction(99, 8)
    if raw_wedge != Fraction(-99, 4) or incoming != Fraction(99, 4) or incoming / retained != 2:
        raise AssertionError("incoming/scalar intrinsic coefficient normalization")
    result = {
        "schema": "direct-splitting-grade14-strict-incoming-radical-first-coordinate-v1",
        "passed": len(set(map(str, ratios))) == 1,
        "source_symbol_support_by_spinor": supports,
        "contracted_N3_symbol_support": len(symbol),
        "source_covariance_sha256": "ee26a69ef8cc80e5c4d453a5b381c1f18cda6df190a4fa40b223e73fc184f8b7",
        "charge_bridge_sha256": "611c5fa0245930e974b72c4bb8feae45cd4d54a2a04ddd2c3e434068348ad66f",
        "scalar_N3_uniqueness_sha256": "facb266eee40cf075c850532bebdf5a70f73480f8eccca03ac0ada72dab7d7e6",
        "scalar_retention_sha256": "21d1cfffbe5d03b11d631580b1220a24f2f60b5217329fb9cf3fa91e32a90d45",
        "Fhat_v3_on_b": 16,
        "charge_pairing_after_T": "Old D is dual to source spinor: delta_(old D,alpha), transported as charge label T(alpha). H already lowers an internal X tensor index and is not inserted twice.",
        "right_Q_rule": "Q_d(r_I t_J)=-(-1)^(|I|+|J|)r_I t_J r_a=-(-1)^|I| r_I r_a t_J in radical-first PBW order. At |I|=2 the actual Q top symbol is minus the raw right exterior wedge.",
        "target_coordinates": [list(x) for x in TARGETS],
        "incoming_numerators": [list(x) for x in coords],
        "raw_right_wedge_coefficient_to_b": str(raw_wedge),
        "actual_Q_extra_sign_on_even_radical_source": -1,
        "scalar_b_coordinates": expected,
        "coordinate_ratios_to_b": ratios,
        "spinor_zero_sign_mutant_coordinate": list(mutant_coordinate),
        "wrong_double_H_numerators": [list(x) for x in wrong_coords],
        "wrong_double_H_scalar_ratio_rejected": True,
        "normalized_incoming_coefficient_to_b": str(incoming),
        "normalized_incoming_to_retained_scalar_Y": str(incoming / retained),
        "boundary": "One invariantly contracted incoming right-radical source test. Proportionality across four coordinates is required before promotion; Fhat scalar v3 projection, intrinsic lattice normalization and quotient still require an independent check.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "ratios": ratios,
                      "support": len(symbol), "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
