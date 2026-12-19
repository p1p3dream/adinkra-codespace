#!/usr/bin/env python3
"""Exact B5 character inventory for homogeneous second-derivative psi lifts."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "src/eleven_dimensional_prepotential.rs"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-psi-q2-hom-inventory.json"
RHO = (9, 7, 5, 3, 1)  # doubled orthogonal coordinates
VECTOR = [(0, 0, 0, 0, 0)]
for axis in range(5):
    for sign in (-2, 2):
        row = [0] * 5
        row[axis] = sign
        VECTOR.append(tuple(row))
SPINOR = list(itertools.product((-1, 1), repeat=5))


def add(*vectors):
    return tuple(sum(v[i] for v in vectors) for i in range(5))


def sym_weights(degree):
    return Counter(add(*(VECTOR[i] for i in indices))
                   for indices in itertools.combinations_with_replacement(
                       range(len(VECTOR)), degree))


def tensor(*characters):
    out = Counter({(0, 0, 0, 0, 0): 1})
    for character in characters:
        next_out = Counter()
        for a, ma in out.items():
            for b, mb in character.items():
                next_out[add(a, b)] += ma * mb
        out = next_out
    return out


def dynkin(weight):
    if not all(weight[i] >= weight[i + 1] for i in range(4)) or weight[4] < 0:
        raise ValueError(weight)
    gaps = [weight[i] - weight[i + 1] for i in range(4)]
    if any(gap & 1 for gap in gaps):
        raise ValueError(weight)
    return tuple(gap // 2 for gap in gaps) + (weight[4],)


def label(labels):
    return "".join(map(str, labels))


def weyl_orbit():
    rows = []
    for perm in itertools.permutations(range(5)):
        inversions = sum(perm[i] > perm[j] for i in range(5)
                         for j in range(i + 1, 5))
        parity = -1 if inversions & 1 else 1
        for signs in itertools.product((-1, 1), repeat=5):
            wrho = tuple(signs[i] * RHO[perm[i]] for i in range(5))
            rows.append((wrho, parity * math.prod(signs)))
    assert len(rows) == 3840 and len({row[0] for row in rows}) == 3840
    return rows


ORBIT = weyl_orbit()


def decompose(character):
    result = {}
    for weight in character:
        try:
            labels = dynkin(weight)
        except ValueError:
            continue
        shifted = add(weight, RHO)
        multiplicity = sum(sign * character.get(tuple(shifted[i] - wrho[i]
                                                     for i in range(5)), 0)
                           for wrho, sign in ORBIT)
        if multiplicity:
            assert multiplicity > 0
            result[label(labels)] = multiplicity
    return dict(sorted(result.items()))


def dimension(labels):
    a = tuple(map(int, labels))
    lam = tuple(2 * sum(a[i:4]) + a[4] for i in range(4)) + (a[4],)
    x = tuple(lam[i] + RHO[i] for i in range(5))
    result = Fraction(1)
    for i in range(5):
        result *= Fraction(x[i], RHO[i])
        for j in range(i + 1, 5):
            result *= Fraction(x[i] - x[j], RHO[i] - RHO[j])
            result *= Fraction(x[i] + x[j], RHO[i] + RHO[j])
    assert result.denominator == 1
    return result.numerator


def theta21_inventory():
    text = SOURCE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1]
    lines = text.split('];', 1)[0].strip().splitlines()
    assert len(lines) == 17
    # Hodge sends theta21 to theta11.
    tokens = lines[11].strip().strip(',').strip('"').split()
    out = Counter()
    for token in tokens:
        if '*' in token:
            count, name = token.split('*', 1)
            out[name] += int(count)
        else:
            out[token] += 1
    return dict(out)


def main():
    spin = Counter(SPINOR)
    vector = Counter(VECTOR)
    baseline = decompose(tensor(vector, spin))
    assert baseline == {"00001": 1, "10001": 1}
    q1_full = decompose(tensor(vector, vector, spin))
    q1_gauge = decompose(tensor(sym_weights(2), spin))
    assert q1_full == {"00001": 2, "01001": 1, "10001": 2, "20001": 1}
    assert q1_gauge == {"00001": 1, "10001": 1, "20001": 1}
    full_char = tensor(sym_weights(2), vector, spin)
    gauge_char = tensor(sym_weights(3), spin)
    assert sum(full_char.values()) == 66 * 11 * 32
    assert sum(gauge_char.values()) == 286 * 32
    full = decompose(full_char)
    gauge = decompose(gauge_char)
    assert sum(dimension(name) * n for name, n in full.items()) == 66 * 11 * 32
    assert sum(dimension(name) * n for name, n in gauge.items()) == 286 * 32
    assert all(full.get(name, 0) >= n for name, n in gauge.items())
    target = theta21_inventory()
    active = sum(target.get(name, 0) * n for name, n in gauge.items())
    total = sum(target.get(name, 0) * n for name, n in full.items())
    active_channels = {name: target.get(name, 0) * n for name, n in gauge.items()
                       if target.get(name, 0) * n}
    inert_channels = {name: target.get(name, 0) * (n - gauge.get(name, 0))
                      for name, n in full.items()
                      if target.get(name, 0) * (n - gauge.get(name, 0))}
    report = {
        "schema": "p06-psi-q2-hom-inventory-v1",
        "grading": "theta degree minus twice momentum degree = 17, so q2 belongs to theta21",
        "domain": "Sym2(V) tensor V tensor S32",
        "gauge_restriction": "Sym3(V) tensor S32 via psi=p tensor epsilon",
        "full_domain_dimension": 66 * 11 * 32,
        "gauge_domain_dimension": 286 * 32,
        "full_domain_irreps": full,
        "gauge_domain_irreps": gauge,
        "theta21_relevant_multiplicities": {name: target.get(name, 0)
                                            for name in sorted(set(full) | set(gauge))},
        "complete_q2_hom_dimension": total,
        "gauge_active_dimension": active,
        "gauge_inert_dimension": total - active,
        "gauge_active_channels": active_channels,
        "gauge_inert_channels": inert_channels,
        "crosscheck_q1_full_irreps": q1_full,
        "crosscheck_q1_gauge_irreps": q1_gauge,
        "source_fixture_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "boundary": "Character count only. No theta21 Clebsch maps, Ward identities, source membership, or image ranks.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "hom": total, "gauge_active": active,
                      "gauge_inert": total - active}))


if __name__ == "__main__":
    main()
