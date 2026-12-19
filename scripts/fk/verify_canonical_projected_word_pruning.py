#!/usr/bin/env python3
"""Verify complete reciprocal support and a matched projected-row replay."""

import argparse
import hashlib
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from audit_canonical_primal_p3_publication import PRIMES
from export_primal_p2_rank_rows import ROWS
from run_frozen_flat_top_leading import put, sh
from verify_canonical_leading_stream import shard_report


PAIR_NUMBER = {ab: k for k, ab in enumerate(combinations_with_replacement(range(11), 2))}


def read(p):
    return json.loads(p.read_bytes())


def support(p, manifest_groups, pairs):
    s = read(p)
    g = s['group']
    assert s['schema'] == '11d-canonical-reciprocal-pair-support-v1'
    assert s['contraction_executed'] is False and s['pairs'] == pairs
    assert s['ordinals'] == manifest_groups[g] == [x['ordinal'] for x in s['lanes']]
    audit = {}
    for lane in s['lanes']:
        weights = lane['reciprocal_words']
        assert len(weights) == lane['word_count'] > 0
        assert len(bytes.fromhex(lane['reciprocal_map_sha256'])) == 32
        counts = [0] * 66
        kept = []
        for i, word in enumerate(weights):
            assert word
            ids = set()
            for pair, coefficient in word:
                k = PAIR_NUMBER[tuple(pair)]
                assert type(coefficient) is int and -2**63 <= coefficient < 2**63 and coefficient
                assert k not in ids
                ids.add(k)
                counts[k] += 1
            if ids.intersection(pairs):
                kept.append(i)
        assert kept == lane['retained_word_ordinals'] and counts == lane['pair_entry_counts']
        packed = json.dumps(weights, separators=(',', ':')).encode()
        audit[lane['ordinal']] = {
            'kept': kept, 'total': len(weights),
            'weights': hashlib.sha256(packed).hexdigest(),
            'reciprocal_map_sha256': lane['reciprocal_map_sha256'],
        }
    return audit


def check_pruned_shard(report, payload, audit, pairs, *, complete):
    """Bind a projected shard to the independent pre-lowering support ledger."""
    assert report['source_transcript_scope'] == 'projected-active-words'
    assert report['canonical_momentum_pair_projection'] == pairs
    cols = report['ordinals']
    end = report['word_end_exclusive']
    assert cols == list(audit)
    assert report['word_start'] == 0 and report['next_word'] == end
    assert 0 < end <= report['word_count_total']
    if complete:
        assert end == report['word_count_total']
    assert len(report['projected_active_word_support']) == len(cols)
    assert len(report['raw_terms_by_lane']) == len(cols)
    for lane, c in zip(report['projected_active_word_support'], cols, strict=True):
        proof = audit[c]
        assert lane['ordinal'] == c and proof['total'] == report['word_count_total']
        assert proof['reciprocal_map_sha256'] == report['source_reciprocal_sha256']
        assert lane['retained_word_ordinals'] == [w for w in proof['kept'] if w < end]
        assert lane['all_reciprocal_weights_sha256'] == proof['weights']
    rows = np.frombuffer(payload, dtype='<u4').reshape(3, len(cols), ROWS, 2)
    for i, p in enumerate(PRIMES):
        assert not np.any(rows[i] >= p)
    assert not np.any(rows[:, :, ~np.isin((np.arange(ROWS) // 64) % 66, pairs)])


def run(a):
    m = read(a.manifest)
    groups = {j['group_index']: j['global_ordinals'] for j in m['jobs'] if j['prime_index'] == 0}
    pairs = a.pairs
    assert pairs == sorted(set(pairs)) and pairs and 0 <= pairs[0] <= pairs[-1] < 66
    audits = {}
    for p in sorted(a.support.glob('pair-support-g*.json')):
        k = int(p.stem.split('-g')[1])
        assert read(p)['group'] == k and k not in audits
        audits[k] = support(p, groups, pairs)
    assert set(audits) == set(a.groups)
    report = dict(schema='11d-canonical-projected-word-pruning-audit-v1', pairs=pairs,
                  manifest_sha256=m['manifest_sha256'], manifest_file_sha256=sh(a.manifest))
    report['support'] = {
        g: {c: {**i, 'omitted': i['total'] - len(i['kept'])} for c, i in lanes.items()}
        for g, lanes in audits.items()
    }
    report['total_words'] = sum(i['total'] for lanes in audits.values() for i in lanes.values())
    report['projected_words'] = sum(len(i['kept']) for lanes in audits.values() for i in lanes.values())
    report['support_files_sha256'] = {p.name: sh(p) for p in sorted(a.support.glob('pair-support-g*.json'))}
    report['matched'] = []
    for before, after in a.compare or []:
        g = read(before)['group']
        end = read(before)['word_end_exclusive']
        cols = groups[g]
        b, br = shard_report(before, cols, end, True, pairs)
        n, nr = shard_report(after, cols, end, True, pairs)
        assert b['group'] == n['group'] == g
        for key in ('source_group_sha256', 'source_pbw_plan_sha256',
                    'source_reciprocal_sha256', 'word_count_total', 'source_momentum_chart'):
            assert b[key] == n[key]
        assert b.get('source_transcript_scope', 'all-words-in-range') == 'all-words-in-range'
        check_pruned_shard(n, nr, audits[g], pairs, complete=False)
        assert sum(n['raw_terms_by_lane']) < sum(b['raw_terms_by_lane'])
        assert n['source_sha256_by_lane'] != b['source_sha256_by_lane']
        assert nr == br
        report['matched'].append(dict(group=g, end=end, group_words=n['word_count_total'],
            rows_sha256=n['rows_sha256'], baseline_report_sha256=sh(before), projected_report_sha256=sh(after),
            baseline_wall_ms=b['wall_ms'], pruned_wall_ms=n['wall_ms'], baseline_raw_terms=b['raw_terms_by_lane'],
            pruned_raw_terms=n['raw_terms_by_lane'], rows_byte_identical=True))
    put(a.output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for k in ('manifest', 'support', 'output'):
        p.add_argument(k, type=Path)
    p.add_argument('--pairs', type=int, nargs='+', default=[0, 1, 20])
    p.add_argument('--groups', type=int, nargs='+', default=list(range(27, 44)))
    p.add_argument('--compare', type=Path, nargs=2, action='append')
    run(p.parse_args())
