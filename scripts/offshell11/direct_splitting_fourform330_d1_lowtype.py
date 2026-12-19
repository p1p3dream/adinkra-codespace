#!/usr/bin/env python3
"""Exact leading four-column screen for the first-D 330 spinor constraint.

Only the displayed N2 source channels are tested.  This is not the complete
kernel of the spinor-valued superfield equation.
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_high_probe as high330
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/lowtype.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(out, key, value):
    out[key] = cd.zadd(out.get(key, (0, 0)), value)


def cleaned(out):
    return {key: value for key, value in out.items() if value != (0, 0)}


def scalar_active_residual(ops, source, inverse):
    """D_active preserves radical PBW N2; target spinor is radical half.

    The physical 44 and 84 are even, so crossing D_active past two radical
    generators has positive sign. B=C Gamma4 is skew, hence B[rad,active].
    """
    out = {}
    for polarization, terms in enumerate(source):
        for physical, a, b, source_value in terms:
            for (radical, active), operator_value in ops[polarization].items():
                for state, physical_value in inverse[physical].items():
                    step, new = cd.active_word(1 << active, state)
                    if step:
                        value = cd.zscale(cd.zmul(cd.zmul(source_value, operator_value),
                                                 physical_value), step)
                        add(out, (radical, new, a, b), value)
    return cleaned(out)


def scalar_radical_residual(ops, source):
    """D_radical wedges N2 to N3; target spinor is active half."""
    out = {}
    for polarization, terms in enumerate(source):
        for physical, a, b, source_value in terms:
            for (radical, active), operator_value in ops[polarization].items():
                if radical in (a, b):
                    continue
                sign = -1 if (radical > a) + (radical > b) & 1 else 1
                triple = tuple(sorted((radical, a, b)))
                value = cd.zscale(cd.zmul(source_value, operator_value), -sign)
                add(out, (active + 16, physical, triple), value)
    return cleaned(out)


def high_residuals(t, inverse):
    """Evaluate the two complete type-16 N2 maps at one faithful Fock column."""
    ops, _, _ = high330.operators(t)
    transverse = cd.read_l(t)
    gamma, _ = raw.read_gamma_maps()
    coupling, _, _ = high330.source_coupling_covariance(gamma)
    needed = {}
    for triple, matrix in coupling.items():
        entries = [(beta, high330.old165.zint(value))
                   for beta, value in enumerate(matrix[:, 0]) if value]
        if len(entries) != 1:
            raise AssertionError("triple-gamma source is not monomial")
        needed[triple] = entries[0]
    sources = {beta: [high.act_channel(channel, 44, transverse, inverse)
                      for channel in raw.source_channels(t, beta)]
               for beta in sorted({item[0] for item in needed.values()})}
    outputs = [{}, {}]
    for triple, (beta, sigma) in needed.items():
        for channel in range(2):
            for (a, b), (operator_value, _) in ops[triple].items():
                for target_spinor, derivative, orientation in ((a, b, 1), (b, a, -1)):
                    for packed, source_value in sources[beta][channel].items():
                        step, new = cd.active_word(1 << derivative, packed >> 8)
                        if step:
                            value = cd.zscale(cd.zmul(cd.zmul(operator_value, sigma),
                                                     source_value), orientation * step)
                            add(outputs[channel],
                                (target_spinor, (new << 8) | (packed & 255)), value)
    return [cleaned(out) for out in outputs]


def isolated(a, b):
    for key in sorted(a):
        if key not in b:
            return [list(key), list(a[key])]
    raise AssertionError("no isolated exact coordinate")


def rank_two(a, b):
    keys = sorted(set(a) | set(b))
    for i, left in enumerate(keys):
        x, y = a.get(left, (0, 0)), b.get(left, (0, 0))
        if x == y == (0, 0):
            continue
        for right in keys[i + 1:]:
            u, v = a.get(right, (0, 0)), b.get(right, (0, 0))
            xy = cd.zmul(x, v)
            yu = cd.zmul(y, u)
            determinant = (xy[0] - yu[0], xy[1] - yu[1])
            if determinant != (0, 0):
                return [list(left), list(right), list(determinant)]
    raise AssertionError("rank-two witness missing")


def main():
    bindings = {}
    for path, expected in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                           (cd.SERIES, cd.SERIES_SHA), (cd.JOIN, cd.JOIN_SHA)):
        actual = sha(path)
        if actual != expected:
            raise AssertionError(f"bound input drift {path}")
        bindings[str(path.relative_to(ROOT))] = actual
    t = cd.charge_dual()
    gamma, charge, screen = scalar.frame()
    ops = scalar.operators(t, gamma, charge, screen)
    r2 = scalar.radical_matrices(t, charge, gamma, screen, 2)
    r3 = scalar.radical_matrices(t, charge, gamma, screen, 3)
    source = [scalar.source_channel_a(r2), scalar.source_channel_b(r3)]
    _, inverse = cd.read_join()
    active = [scalar_active_residual(ops, s, inverse) for s in source]
    radical = [scalar_radical_residual(ops, s) for s in source]
    incoming = high_residuals(t, inverse)
    # Disjoint physical 44/84 factors give an exact rank-two scalar minor.
    scalar_witness = [isolated(active[0], active[1]),
                      isolated(active[1], active[0])]
    # The two incoming channels are different Spin(9) intertwiners; test their
    # full residuals, not basis vectors in isolation.
    incoming_witness = rank_two(incoming[0], incoming[1])
    if any(not x for x in active + radical + incoming):
        raise AssertionError("unexpected zero residual")
    mutation = dict(active[0])
    key = tuple(scalar_witness[0][0])
    mutation[key] = cd.zadd(mutation[key], (1, 0))
    if mutation == active[0]:
        raise AssertionError("single-coordinate mutation escaped")
    report = {
        "schema": "direct-splitting-fourform330-d1-lowtype-v1",
        "passed": True,
        "constraint": "T_alpha(C)=sum_abcd,beta (C Gamma_abcd)_{alpha beta} D_beta C_abcd",
        "null_frame": "p=v1, D labels charge-dual T, active 16 and radical 16",
        "tested_sources": ["scalar 44xradical36 N2", "scalar 84xradical84 N2",
                           "incoming y4 N2, alpha0", "incoming y2 N2, alpha0"],
        "scalar_active_n2_support": [len(x) for x in active],
        "scalar_radical_n3_support": [len(x) for x in radical],
        "incoming_active_n2_support": [len(x) for x in incoming],
        "scalar_active_n2_rank2_witness": scalar_witness,
        "incoming_active_n2_rank2_witness": incoming_witness,
        "interpretation": "The displayed two-dimensional scalar K36,N2 subspace has zero intersection with ker T at leading order when considered by itself. The two displayed incoming N2 maps also have independent nonzero T residuals at the tested faithful Fock column. Other external-four-form source channels, including N1 channels whose radical-D action enters N2, may cancel these residuals.",
        "mutation_detected": mutation != active[0],
        "bindings": bindings,
        "boundary": "Necessary leading low-type screen only. This is NOT a complete scalar-source kernel test: K1,N1 of the bare scalar superfield is zero, but external 330 tensor K_N1 may contain singlets. Other four-form polarizations and N grades can mix with the displayed channels. Higher-s corrections, complete ker T, and intrinsic Fhat image remain unclassified. No no-head or irreducibility theorem follows.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "scalar_support": report["scalar_active_n2_support"],
                      "incoming_support": report["incoming_active_n2_support"]}))


if __name__ == "__main__":
    main()
