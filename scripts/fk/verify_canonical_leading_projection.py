#!/usr/bin/env python3
"""Check an immutable momentum-pair projection against full canonical rows."""

import argparse
from pathlib import Path

import numpy as np

from export_primal_p2_rank_rows import ROWS
from run_frozen_flat_top_leading import load, put, sh
from verify_canonical_leading_stream import shard_report


def run(full,projected,pair_certificate,out):
    C=load(pair_certificate)
    assert C['pairs']==[0,1] and set(q['exact_finite_field_rank'] for q in C['proof_by_prime'].values())=={42}
    pairs=load(projected)['canonical_momentum_pair_projection']
    assert pairs==sorted(set(pairs)) and set(C['pairs'])<=set(pairs)
    b=load(full);g=b['group']
    cols,words=b['ordinals'],b['next_word']
    assert (g,words,cols) in [(0,6,[0]),(32,2,[53,54])]
    A,x=shard_report(full,cols,words,True)
    B,y=shard_report(projected,cols,words,True,pairs)
    for k in ('group','word_count_total','source_group_sha256','source_pbw_plan_sha256',
              'source_reciprocal_sha256','source_sha256_by_lane','raw_terms_by_lane'):
        assert A[k]==B[k]
    x,y=(np.frombuffer(a,dtype='<u4').reshape(3,len(cols),ROWS,2) for a in (x,y))
    use=np.isin((np.arange(ROWS)//64)%66,pairs)
    assert np.array_equal(y[:,:,use],x[:,:,use])
    assert not np.any(y[:,:,~use]) and np.any(y[:,:,use])
    assert np.any(x[:,:,~use])
    put(out,dict(schema='11d-canonical-leading-two-pair-projection-parity-v1',
        group=g,words=words,pairs=pairs,actual_compared_rows=int(np.count_nonzero(use)),
        source_columns=cols,selected_rows_byte_identical=True,outside_projection_zero=True,
        source_transcript_unchanged=True,full_wall_ms=A['wall_ms'],projected_wall_ms=B['wall_ms'],
        full_report_sha256=sh(full),projected_report_sha256=sh(projected),
        first_42_certificate_sha256=sh(pair_certificate),physical_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('full','projected','pair_certificate','out'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
