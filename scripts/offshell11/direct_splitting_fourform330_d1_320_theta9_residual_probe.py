#!/usr/bin/env python3
"""Exact bounded theta-nine momentum-residual rows for the theta-eight witness."""
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PREFLIGHT = BASE / 'theta10_lift_preflight.json'
ACTIONS = BASE / 'theta8_leading_projected_actions.bin'
GROUPS = ['k3_84p', 'k4_126', 'k4_36', 'k5_84n']
SOURCES = [BASE / f'theta8_leading_28term_physical_{group}.bin' for group in GROUPS]
OUT = BASE / 'theta9_residual_probe.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path):
    with path.open('rb') as handle:
        if handle.read(8) != b'TH8PHY01':
            raise AssertionError('physical magic')
        count = struct.unpack('<Q', handle.read(8))[0]
        seen = 0
        while seen < count:
            chunk = handle.read(min(count - seen, 1 << 16) * 16)
            if not chunk or len(chunk) % 16:
                raise AssertionError('short physical payload')
            for row in struct.iter_unpack('<IIii', chunk):
                yield row
                seen += 1
        if handle.read(1):
            raise AssertionError('physical trailing data')


def actions():
    with ACTIONS.open('rb') as handle:
        if handle.read(8) != b'TH8ACT01':
            raise AssertionError('action magic')
        if struct.unpack('<III', handle.read(12)) != (330, 32, 11):
            raise AssertionError('action shape')
        data = handle.read()
    if len(data) != 330 * 32 * 11 * 4:
        raise AssertionError('action length')
    table = {}
    inverse = defaultdict(list)
    rows = iter(struct.iter_unpack('<BBbb', data))
    for form in range(330):
        for beta in range(32):
            entries = [next(rows) for _ in range(11)]
            table[form, beta] = entries
            for a, alpha, re, im in entries:
                inverse[a, alpha, beta].append((form, re, im))
    return table, inverse


def add_complex(pair, re, im, factor_re, factor_im):
    pair[0] += re * factor_re - im * factor_im
    pair[1] += re * factor_im + im * factor_re


def main():
    pre = json.loads(PREFLIGHT.read_text())
    if not pre['passed']:
        raise AssertionError('preflight')
    paction = {rho: (beta, sign) for beta, rho, sign in
               pre['momentum_term_active_spinor_entries']}
    if len(paction) != 16:
        raise AssertionError('momentum rank')
    table, inverse = actions()
    candidates = set()
    first = None
    for path in SOURCES:
        for index, (form, mask, re, im) in enumerate(records(path)):
            if first is None:
                first = (form, mask, re, im)
            if index >= 64:
                break
            for rho, (beta, _) in paction.items():
                if mask >> rho & 1:
                    continue
                target = mask | (1 << rho)
                for a, alpha, ar, ai in table[form, beta]:
                    if ar or ai:
                        candidates.add((a, alpha, target))
    if len(candidates) < 512:
        raise AssertionError(('candidate count', len(candidates)))
    selected = sorted(candidates, key=lambda row:
                      (hashlib.blake2b(str(row).encode(), digest_size=8).digest(), row))[:512]
    # Include a deterministic first-record mutation target.
    form, mask, _, _ = first
    for rho, (beta, _) in paction.items():
        if mask >> rho & 1:
            continue
        a, alpha, _, _ = table[form, beta][0]
        control = (a, alpha, mask | (1 << rho))
        break
    if control not in selected:
        selected.append(control)
    query = defaultdict(list)
    for rowid, (a, alpha, target) in enumerate(selected):
        for rho, (beta, psign) in paction.items():
            if not (target >> rho & 1):
                continue
            source_mask = target ^ (1 << rho)
            orientation = -1 if (source_mask & ((1 << rho) - 1)).bit_count() & 1 else 1
            for source_form, ar, ai in inverse[a, alpha, beta]:
                if ar or ai:
                    query[source_form, source_mask].append(
                        (rowid, orientation * psign * ar, orientation * psign * ai))
    output = [[0, 0] for _ in selected]
    read = 0
    hits = 0
    mutation = [0, 0]
    for path in SOURCES:
        for form, mask, re, im in records(path):
            if mask.bit_count() != 8 or form >= 330:
                raise AssertionError('source ABI')
            for rowid, ar, ai in query.get((form, mask), ()):
                add_complex(output[rowid], re, im, ar, ai)
                hits += 1
                if read == 0 and rowid == selected.index(control):
                    mutation[0] += ar
                    mutation[1] += ai
            read += 1
    if not any(mutation):
        raise AssertionError('mutation control inactive')
    nonzero = [[*row, *value] for row, value in zip(selected, output) if any(value)]
    report = {
        'schema': 'direct-splitting-fourform330-320-theta9-momentum-residual-probe-v1',
        'passed': True,
        'sampled_target_rows': len(selected),
        'nonzero_sampled_rows': len(nonzero),
        'first_nonzero': nonzero[0] if nonzero else None,
        'control_row': [*control, *output[selected.index(control)]],
        'first_source_record_plus_one_mutation_delta': mutation,
        'physical_records_read': read,
        'relevant_source_action_hits': hits,
        'source_radical_degrees': [3, 4, 5],
        'target_radical_degrees': [3, 4, 5],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     [PREFLIGHT, ACTIONS, *SOURCES]},
        'boundary': 'Exact fixed-witness momentum residual on 513 deterministic target rows only. Nonzero proves only that a theta-ten correction is needed. Zero would not prove the residual vanishes. No theta-ten image or lift is tested.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rows': len(selected), 'nonzero': len(nonzero),
                      'first_nonzero': report['first_nonzero']}))


if __name__ == '__main__':
    main()
