#!/usr/bin/env python3
"""Ambient five-channel N2 residual block of the Γ4D four-form constraint."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as f
import direct_splitting_fourform330_d1_lowtype as low
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

PAIRS = list(itertools.combinations(range(9), 2))
TRIPLES = list(itertools.combinations(range(9), 3))
QUADS = list(itertools.combinations(range(9), 4))
FULL = tuple(range(9))
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/fivecol.json"
K9 = ROOT / "results/direct_splitting_vector_spinor320_k9n1_20261031/source.json"


def z(x):
    a, b = int(round(x.real)), int(round(x.imag))
    if abs(x - complex(a, b)) > 1e-8:
        raise AssertionError("non-Gaussian coefficient")
    return a, b


def sign(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i + 1, len(items))) & 1 else 1


def operators(t, c, h, null):
    out = []
    for indices in (QUADS if null is None else TRIPLES):
        m = c @ null if null is not None else c.copy()
        for i in indices:
            m = m @ h[i]
        words = {}
        for a in range(32):
            for b in range(a + 1, 32):
                value = z(m[a, b])
                if value == (0, 0):
                    continue
                aa, sa = t[a]
                bb, sb = t[b]
                coeff = cd.zscale(value, sa * sb)
                if aa > bb:
                    aa, bb = bb, aa
                    coeff = cd.zscale(coeff, -1)
                if null is not None:
                    if not (aa < bb < 16):
                        raise AssertionError("84n is not radical-radical")
                elif not (aa < 16 <= bb):
                    raise AssertionError("126 is not mixed radical-active")
                words[(aa, bb)] = coeff
        out.append(words)
    return out


def source_126(rad2, rad3):
    index3 = {x: 44 + i for i, x in enumerate(TRIPLES)}
    wedge, contracted = [], []
    for ext in QUADS:
        complement = tuple(i for i in FULL if i not in ext)
        wa, co = {}, {}
        for physical in itertools.combinations(complement, 3):
            radical = tuple(i for i in complement if i not in physical)
            wa[(index3[physical], radical)] = sign(physical + radical + ext)
        for common in complement:
            for first in itertools.combinations(ext, 2):
                second = tuple(i for i in ext if i not in first)
                a = tuple(sorted((common,) + first))
                b = tuple(sorted((common,) + second))
                coeff = sign((common,) + first) * sign((common,) + second) * sign(first + second)
                key = index3[a], b
                co[key] = co.get(key, 0) + coeff
        wedge.append(f.expand(wa, rad2))
        contracted.append(f.expand(co, rad3))
    return wedge, contracted


def form_action(form, r, s):
    out = {}
    for slot, old in enumerate(form):
        if old not in (r, s):
            continue
        new = s if old == r else r
        changed = form[:slot] + (new,) + form[slot + 1:]
        orientation = sign(changed)
        if orientation:
            key = tuple(sorted(changed))
            out[key] = out.get(key, 0) + (-2 if old == r else 2) * orientation
    return {key: value for key, value in out.items() if value}


def raw_126(ext, kind):
    complement = tuple(i for i in FULL if i not in ext)
    out = {}
    if kind == 'hodge_wedge':
        for physical in itertools.combinations(complement, 3):
            radical = tuple(i for i in complement if i not in physical)
            out[(physical, radical)] = sign(physical + radical + ext)
    else:
        for common in complement:
            for first in itertools.combinations(ext, 2):
                second = tuple(i for i in ext if i not in first)
                a = tuple(sorted((common,) + first))
                b = tuple(sorted((common,) + second))
                coeff = sign((common,) + first) * sign((common,) + second) * sign(first + second)
                out[(a, b)] = out.get((a, b), 0) + coeff
    return {key: value for key, value in out.items() if value}


def form126_covariance():
    checks = {}
    for kind in ('hodge_wedge', 'metric_contraction'):
        maps = {ext: raw_126(ext, kind) for ext in QUADS}
        compared = 0
        for r, s in PAIRS:
            for ext, terms in maps.items():
                lhs, rhs = {}, {}
                for (physical, radical), value in terms.items():
                    for changed, factor in form_action(physical, r, s).items():
                        key = changed, radical
                        lhs[key] = lhs.get(key, 0) + factor * value
                    for changed, factor in form_action(radical, r, s).items():
                        key = physical, changed
                        lhs[key] = lhs.get(key, 0) + factor * value
                for changed_ext, factor in form_action(ext, r, s).items():
                    for key, value in maps[changed_ext].items():
                        rhs[key] = rhs.get(key, 0) + factor * value
                lhs = {key: value for key, value in lhs.items() if value}
                rhs = {key: value for key, value in rhs.items() if value}
                if lhs != rhs:
                    raise AssertionError(f'126 tensor Lie covariance {kind,r,s,ext}')
                compared += len(set(lhs) | set(rhs))
        checks[kind] = compared
    if checks != {'hodge_wedge': 25200, 'metric_contraction': 75600}:
        raise AssertionError('126 tensor covariance count')
    return checks


def dual_gamma_covariance(t, h):
    td = np.zeros((16, 16), dtype=np.int64)
    for old, (new, value) in enumerate(t[:16]):
        td[new, old] = value
    gamma = [td @ x[:16, :16] @ td.T for x in h]
    checks = 0
    for r, s in PAIRS:
        generator = -(h[r] @ h[s])[:16, :16].T
        for i in range(9):
            residual = generator @ gamma[i] - gamma[i] @ generator
            wanted = (-2 * gamma[s] if i == r else
                      2 * gamma[r] if i == s else np.zeros_like(residual))
            if not np.array_equal(residual, wanted):
                raise AssertionError(f'dual gamma Lie covariance {r,s,i}')
            checks += 256
    wrong_generator = -(h[0] @ h[1])[:16, :16].T
    wrong_gamma = [x[:16, :16] for x in h]
    if np.array_equal(wrong_generator @ wrong_gamma[0] - wrong_gamma[0] @ wrong_generator,
                      -2 * wrong_gamma[1]):
        raise AssertionError('missing charge-dual mutation undetected')
    return checks


def source_84n(t, h):
    data = json.loads(K9.read_text())
    x = np.zeros((9, 128, 16), dtype=np.complex128)
    for i, column in enumerate(data["columns"]):
        for physical, label, re, im in column:
            x[i, physical, label] = complex(re, im)
    td = np.zeros((16, 16), dtype=np.int64)
    for old, (new, s) in enumerate(t[:16]):
        td[new, old] = s
    gs = [td @ m[:16, :16] @ td.T for m in h]
    out = []
    for i, j, k in TRIPLES:
        mat = x[i] @ (gs[j] @ gs[k]).T + x[j] @ (gs[k] @ gs[i]).T + x[k] @ (gs[i] @ gs[j]).T
        terms = []
        for physical in range(128):
            for radical in range(16):
                value = z(mat[physical, radical])
                if value != (0, 0):
                    terms.append((128 + physical, radical, value))
        out.append(terms)
    return out


def residual_84n(ops, source, inverse):
    out = {}
    for polarization, terms in enumerate(source):
        for physical, a, coefficient in terms:
            for (target, derivative), operator in ops[polarization].items():
                if derivative == a:
                    continue
                pair = tuple(sorted((derivative, a)))
                wedge = -1 if derivative > a else 1
                for state, physical_value in inverse[physical].items():
                    value = cd.zscale(cd.zmul(cd.zmul(coefficient, operator), physical_value), wedge)
                    low.add(out, (target, state, pair[0], pair[1]), value)
    return low.cleaned(out)


def rank_mod(columns, prime):
    keys = sorted(set().union(*(set(x) for x in columns)))
    basis = {}
    for col in columns:
        v = {k: (a % prime, b % prime) for k, (a, b) in col.items() if (a % prime or b % prime)}
        # Gaussian coefficients are treated as pairs of Fp coordinates. A
        # nonzero rational minor is witnessed by the real-coordinate rank.
        w = {2 * i + component: value for i, key in enumerate(keys)
             for component, value in enumerate(v.get(key, (0, 0))) if value}
        while w:
            pivot = min(w)
            if pivot not in basis:
                inv = pow(w[pivot], -1, prime)
                basis[pivot] = {k: value * inv % prime for k, value in w.items()}
                break
            factor = w[pivot]
            w = {k: (w.get(k, 0) - factor * basis[pivot].get(k, 0)) % prime
                 for k in set(w) | set(basis[pivot])}
            w = {k: value for k, value in w.items() if value}
    return len(basis), sorted(basis), keys


def determinant(matrix):
    from fractions import Fraction
    a = [[Fraction(x) for x in row] for row in matrix]
    d = Fraction(1)
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            d = -d
        q = a[i][i]
        d *= q
        for j in range(i + 1, len(a)):
            factor = a[j][i] / q
            for k in range(i, len(a)):
                a[j][k] -= factor * a[i][k]
    if d.denominator != 1:
        raise AssertionError("integer determinant expected")
    return int(d)


def main():
    t = cd.charge_dual()
    g, c, h = f.frame()
    k9_receipt_path = K9.parent / 'receipt.json'
    k9_receipt = json.loads(k9_receipt_path.read_text())
    if hashlib.sha256(K9.read_bytes()).hexdigest() != k9_receipt['payload_sha256']:
        raise AssertionError('bound K9 source drift')
    tensor_checks = form126_covariance()
    dual_gamma_checks = dual_gamma_covariance(t, h)
    _, inverse = cd.read_join()
    r2 = f.radical_matrices(t, c, g, h, 2)
    r3 = f.radical_matrices(t, c, g, h, 3)
    ops36 = f.operators(t, g, c, h)
    s36 = [f.source_channel_a(r2), f.source_channel_b(r3)]
    columns = [low.scalar_active_residual(ops36, x, inverse) for x in s36]
    ops126 = operators(t, c, h, None)
    s126 = source_126(r2, r3)
    columns += [low.scalar_active_residual(ops126, x, inverse) for x in s126]
    ops84n = operators(t, c, h, g[6])
    s84n = source_84n(t, h)
    columns.append(residual_84n(ops84n, s84n, inverse))
    ranks = {str(p): rank_mod(columns, p)[0] for p in (65521, 65537)}
    if ranks != {'65521': 5, '65537': 5}:
        raise AssertionError('five-column rank')
    _, pivots, keys = rank_mod(columns, 65521)
    rows = []
    for pivot in pivots:
        key, component = keys[pivot // 2], pivot % 2
        rows.append([column.get(key, (0, 0))[component] for column in columns])
    det = determinant(rows)
    if not det:
        raise AssertionError('exact witness determinant')
    report = {
        'schema': 'direct-splitting-fourform330-d1-fivecol-v1', 'passed': True,
        'source_channels': ['36/N2 physical44-rad36', '36/N2 physical84-rad84',
                            '126/N2 physical84-rad36 Hodge wedge',
                            '126/N2 physical84-rad84 contraction',
                            '84n/N1 physical128-rad16 gamma wedge'],
        'N2_radical_target_support': [len(x) for x in columns],
        'rank_mod': ranks,
        'form126_full_lie_coordinate_checks': tensor_checks,
        'dual_gamma_lie_entry_checks': dual_gamma_checks,
        'missing_charge_dual_mutation_detected': True,
        'K9_source_full_dual_covariance_checks': k9_receipt['canonical_D_dual_covariance_entry_checks'],
        'exact_five_by_five_witness': {'pivot_rows': pivots, 'matrix': rows,
                                      'determinant': det},
        'source_N2_Csigma_status': '36 channels admitted; 126 and 84n source membership not needed for an ambient injectivity conclusion',
        'boundary': 'Full rank on the five explicitly constructed candidate scalar channels in the radical-target-spinor N2 residual block. Algebraic and full Spin9 covariance controls pass, but independent variance/audit is required before complete five-channel exclusion is promoted. Four 84p/N3 scalar-image channels and their other constraint blocks remain open. No physical-head theorem.',
        'bindings': {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                     for path in (cd.GAMMA, cd.SCREEN, cd.JOIN, K9, k9_receipt_path)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': hashlib.sha256(OUT.read_bytes()).hexdigest(),
                      'supports': report['N2_radical_target_support'],
                      'rank': ranks, 'determinant': det}))


if __name__ == '__main__':
    main()
