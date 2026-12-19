#!/usr/bin/env python3
"""Exact Chevalley transport of the four 84p/N3 source highest copies."""
import hashlib
import gzip
import itertools
import json
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
import p06_selector_n1_128_live_total768_couplings as lower
from direct_splitting_fourform330_d1_fivecol import sign

IN = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_highest.json'
OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_lowering.json'
PAYLOAD = OUT.with_name('84p_n3_intertwiners.json.gz')
SPIN_LOWER = [{spin.spin_raise(index, root): index for index in range(16)
               if spin.spin_raise(index, root) is not None} for root in range(4)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def put(out, key, value):
    out[key] = out.get(key, Fraction(0)) + value
    if not out[key]:
        del out[key]


def ext_lower(source, root):
    out = {}
    for triple, value in source.items():
        for slot, old in enumerate(triple):
            moved = lower.vector_lower(old, root)
            if moved is None:
                continue
            changed = triple[:slot] + (moved[0],) + triple[slot + 1:]
            orientation = sign(changed)
            if orientation:
                put(out, tuple(sorted(changed)), value * moved[1] * orientation)
    return out


def source_lower(source, root):
    out = {}
    for (vector, physical, radial), value in source.items():
        moved = lower.vector_lower(vector, root)
        if moved is not None:
            put(out, (moved[0], physical, radial), value * moved[1])
        moved = SPIN_LOWER[root].get(physical)
        if moved is not None:
            put(out, (vector, moved, radial), value)
        for slot, old in enumerate(radial):
            moved = SPIN_LOWER[root].get(old)
            if moved is None:
                continue
            changed = radial[:slot] + (moved,) + radial[slot + 1:]
            orientation = sign(changed)
            if orientation:
                put(out, (vector, physical, tuple(sorted(changed))),
                    value * orientation)
    return out


def subtract_scaled(out, old, factor):
    for key, value in old.items():
        put(out, key, -factor * value)


def main():
    data = json.loads(IN.read_text())
    if not data['passed'] or data['multiplicity'] != 4:
        raise AssertionError('highest source drift')
    seeds = [{(v, a, tuple(radial)): Fraction(coefficient)
              for v, a, radial, coefficient in column} for column in data['basis']]
    queue = deque([({(0, 1, 2): Fraction(1)}, seeds, ())])
    basis = {}
    independent_paths = []
    dependent_checks = 0
    max_depth = max_source_support = 0
    while queue:
        external, sources, path = queue.popleft()
        e = dict(external)
        k = [dict(x) for x in sources]
        while e:
            pivot = min(e)
            old = basis.get(pivot)
            if old is None:
                break
            factor = e[pivot]
            subtract_scaled(e, old[0], factor)
            for target, prior in zip(k, old[1]):
                subtract_scaled(target, prior, factor)
        if not e:
            if any(k):
                raise AssertionError(f'lowering path inconsistency {path}')
            dependent_checks += 1
            continue
        pivot = min(e)
        scale = e[pivot]
        e = {key: value / scale for key, value in e.items()}
        k = [{key: value / scale for key, value in column.items()} for column in k]
        basis[pivot] = (e, k)
        independent_paths.append(list(path))
        max_depth = max(max_depth, len(path))
        max_source_support = max(max_source_support, *(len(x) for x in k))
        # Use the unreduced genuine orbit vector for subsequent lowering.
        for root in range(4):
            next_external = ext_lower(external, root)
            if next_external:
                queue.append((next_external,
                              [source_lower(x, root) for x in sources], path + (root,)))
    if len(basis) != 84:
        raise AssertionError(f'external 84 dimension {len(basis)}')
    standard = []
    denominators = set()
    for external_basis in itertools.combinations(range(9), 3):
        remaining = {external_basis: Fraction(1)}
        out = [{}, {}, {}, {}]
        while remaining:
            pivot = min(remaining)
            previous = basis.get(pivot)
            if previous is None:
                raise AssertionError('external basis missing pivot')
            factor = remaining[pivot]
            subtract_scaled(remaining, previous[0], factor)
            for target, source in zip(out, previous[1]):
                for key, value in source.items():
                    put(target, key, factor * value)
        standard.append([[[v, a, list(radial), value.numerator, value.denominator]
                          for (v, a, radial), value in sorted(column.items())]
                         for column in out])
        denominators.update(value.denominator for column in out for value in column.values())
    payload = {'schema': 'direct-splitting-fourform330-d1-84p-n3-intertwiners-v1',
               'external_basis_order': 'lexicographic Lambda3 abstract V9',
               'intertwiners': standard}
    encoded = json.dumps(payload, separators=(',', ':')).encode('utf-8')
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           compresslevel=6, mtime=0) as handle:
            handle.write(encoded)
    report = {
        'schema': 'direct-splitting-fourform330-d1-84p-n3-lowering-v1',
        'passed': True, 'external_dimension': len(basis),
        'source_copies': 4, 'independent_paths': independent_paths,
        'dependent_path_consistency_checks': dependent_checks,
        'max_lowering_depth': max_depth,
        'max_reduced_source_support': max_source_support,
        'standard_intertwiner_support': [sum(len(row[j]) for row in standard)
                                         for j in range(4)],
        'standard_intertwiner_denominators': sorted(denominators),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'highest_receipt_sha256': sha(IN),
        'boundary': 'Exact abstract Spin9 intertwiner transport only. External invariant contraction, physical/Morita variance, C_sigma membership and Γ4D/Fhat action remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'dimension': len(basis), 'dependent_checks': dependent_checks,
                      'max_depth': max_depth, 'max_support': max_source_support}))


if __name__ == '__main__':
    main()
