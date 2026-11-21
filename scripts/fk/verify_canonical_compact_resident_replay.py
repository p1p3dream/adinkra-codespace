#!/usr/bin/env python3
"""Require exact resident row and transcript parity before timing the CUDA pair."""

import argparse
import hashlib
import json
from pathlib import Path

from run_frozen_flat_top_leading import put, sh


TELEMETRY = {
    'cuda_kernel_ms', 'wall_ms', 'source_setup_ms',
    'source_traversal_ms', 'cuda_lowering_ms_all_lanes',
}


def compare(a, b):
    x, y = [json.loads(p.read_bytes()) for p in (a, b)]
    assert y.pop('compact_resident_leading_hook') is True
    assert 'compact_resident_leading_hook' not in x
    assert x['event'] == 'leading_shard_published'
    assert x['canonical_momentum_pair_projection'] == [0, 1, 20]
    assert x['source_transcript_scope'] == 'projected-active-words'
    assert x['next_word'] == x['word_end_exclusive'] > x['word_start']
    assert x['raw_terms_by_lane'] and all(v > 0 for v in x['raw_terms_by_lane'])
    assert x['nonzero'] > 0
    assert {k:v for k,v in x.items() if k not in TELEMETRY} == {
        k:v for k,v in y.items() if k not in TELEMETRY}
    rows = a.with_suffix('.rows').read_bytes()
    assert rows == b.with_suffix('.rows').read_bytes()
    assert hashlib.sha256(rows).hexdigest() == x['rows_sha256']
    assert len(rows) == 3 * len(x['ordinals']) * x['rows_per_column'] * 8
    return dict(group=x['group'], ordinals=x['ordinals'],
                words=[x['word_start'],x['word_end_exclusive']],
                rows_sha256=x['rows_sha256'], source_sha256_by_lane=x['source_sha256_by_lane'],
                baseline_report_sha256=sh(a), candidate_report_sha256=sh(b),
                raw_terms_by_lane=x['raw_terms_by_lane'], gaussian_cells=len(rows)//8,
                wall_ms=[x['wall_ms'],y['wall_ms']],
                kernel_ms=[x['cuda_kernel_ms'],y['cuda_kernel_ms']],
                checked_algebraic_fields_identical=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--pair',type=Path,nargs=2,action='append',required=True)
    a=parser.parse_args()
    put(a.output,{'schema':'11d-compact-resident-leading-exact-replay-v1',
                  'replays':[compare(*p) for p in a.pair]})
