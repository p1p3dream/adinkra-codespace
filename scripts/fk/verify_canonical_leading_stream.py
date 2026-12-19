#!/usr/bin/env python3
"""Verify resident canonical leading bytes against actual full or bounded checkpoints."""

import argparse
import hashlib
import struct
from pathlib import Path

from audit_canonical_primal_p3_publication import audit, PRIMES
from export_primal_p2_rank_rows import ROWS, collect, load
from run_frozen_flat_top_leading import put, sh


PLAN = "dbf9090328db81486dd3f2c158591f97fba3673bb44bdbc12c09c72ee24dff6e"
SCHEMA = "11d-primal-weyl-leading-pbw-sketch-shard-v1"


def shard_report(path, groups, width, native, pairs=None):
    R=load(path)
    assert R['schema']==SCHEMA and R['event']=='leading_shard_published'
    assert R['physical_x5_readout_sha256'] is None and R['source_gauge_profile']=='first-cartesian-axis'
    assert R['integer_plan_input_scale']==1 and R['plan_sha256']==PLAN
    assert R['ordinals']==groups and R['frozen_group_ordinals']==groups
    assert R['row_layout']=='prime-column-row-gaussian-u32-le'
    assert R['primes']==list(PRIMES) and R['rows_per_column']==R['active_rows_per_column']==ROWS
    assert R['resident_leading_hook'] is native and not R['resident_cubic_hook']
    assert R.get('canonical_momentum_pair_projection')==pairs
    assert R['word_start']==0 and R['next_word']==R['word_end_exclusive']==width
    z=path.with_suffix('.rows').read_bytes()
    assert hashlib.sha256(z).hexdigest()==R['rows_sha256'] and len(z)==3*len(groups)*ROWS*8
    return R,z


def run(root,part,reference0,baseline,resident,late_baseline,late_resident,out,partial_sha):
    a=Path('probe-output')
    whole=load(reference0/a/'jobs/p3-g0-mp012/checkpoint.json')
    term=load(reference0/a/'jobs/p3-g0-mp012/status.json')
    m=load(reference0/a/'p3-production-manifest.json')
    prior=audit(reference0,0,[0],expected_words=6)
    n,z=shard_report(resident,[0],6,True)
    q,b=shard_report(baseline,[0],6,False)
    assert z==b
    assert n['word_count_total']==q['word_count_total']==6
    hits=[]
    for p in PRIMES:
        expected=collect(m,[(whole,term['result'])],p)[0]
        hits.append(expected)
    assert z==b''.join(hits)
    for k in ('source_group_sha256','source_pbw_plan_sha256','source_sha256_by_lane','raw_terms_by_lane','source_reciprocal_sha256'):
        assert n[k]==q[k]
    for r in term['result']:
        assert r['source_group_sha256']==n['source_group_sha256']
        assert r['pbw_plan_sha256']==n['source_pbw_plan_sha256']
        assert r['source_terms_sha256']==n['source_sha256_by_lane']
        assert r['raw_terms_per_column']==n['raw_terms_by_lane']
    assert sh(part)==partial_sha
    c=load(part)
    assert c['group_index']==32 and c['manifest_sha256']==m['manifest_sha256']
    assert c['next_word_ordinal']==2 and c['state']=='running'
    all_rows=[]
    for s,p in zip(c['primes'],PRIMES,strict=True):
        assert s['prime']==p and s['next_word_ordinal']==2 and s['p2_batches_folded']>0
        for v in s['p2_rows']:
            assert len(v)==ROWS and all(0<=w['real']<p and 0<=w['imaginary']<p for w in v)
            all_rows.append(struct.pack(f'<{2*ROWS}I',*(t for w in v for t in (w['real'],w['imaginary']))))
    rr,x=shard_report(late_resident,[53,54],2,True)
    bb,y=shard_report(late_baseline,[53,54],2,False)
    assert rr['word_count_total']==bb['word_count_total']==116
    assert rr['group']==bb['group']==32 and x==y==b''.join(all_rows)
    for k in ('source_group_sha256','source_pbw_plan_sha256','source_sha256_by_lane','raw_terms_by_lane','source_reciprocal_sha256'):
        assert rr[k]==bb[k]
    for s in c['primes']:
        assert s['pbw_plan_sha256']==rr['source_pbw_plan_sha256']
        assert s['source_group_sha256']==rr['source_group_sha256']
        assert s['raw_terms_per_column']==rr['raw_terms_by_lane']
    put(out,dict(schema='11d-resident-canonical-leading-actual-parity-v1',plan_sha256=PLAN,
        full_group=0,full_words=6,full_checkpoint_sha256=prior['checkpoint_file_sha256'],
        full_output_sha256=n['rows_sha256'],full_source_sha256=n['source_sha256_by_lane'],
        later_group=32,later_words=2,later_checkpoint_sha256=partial_sha,later_output_sha256=rr['rows_sha256'],
        later_source_sha256=rr['source_sha256_by_lane'],full_group_output_matches_both_paths=True,
        later_bounded_output_matches_both_paths=True,all_static_input_scale_one=True,
        baseline_ms=[q['wall_ms'],bb['wall_ms']],resident_ms=[n['wall_ms'],rr['wall_ms']],
        provenance_sha256={p.name:sh(p) for p in (baseline,resident,late_baseline,late_resident)},
        private_build_root=str(root),cubic_output_claim=False,physical_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','part','reference0','baseline','resident','late_baseline','late_resident','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--partial-sha',required=True)
    run(**vars(a.parse_args()))
