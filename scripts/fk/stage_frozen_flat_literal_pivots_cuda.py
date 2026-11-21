#!/usr/bin/env python3
"""Select a reproducible literal row and column square using exact CUDA rank."""

import argparse
import os
from pathlib import Path
import subprocess

import numpy as np

from fixed_frozen_flat30_gaussian_lift import plan, pivots
from run_frozen_flat_top_leading import load, put, sh
from seal_frozen_flat29_degree3 import determinant


def run(out, rank):
    den=load(out/'dense-inputs.json')
    dev=load(out/'band-device.json')
    assert den['source_row_sha256']==dev['output_sha256']
    p,m,n=(den[k] for k in ('prime','rows','columns'))
    assert p==257
    coeff=out/'coeff.u16c'
    assert sh(coeff)==den['files'][coeff.name]
    source=np.memmap(coeff,dtype='<u2',mode='r',shape=(n,m))
    trans=out/'row-pivots-transpose.u16c'
    with trans.open('wb') as f:
        for j in range(0,m,2048):
            np.ascontiguousarray(source[:,j:j+2048].T).tofile(f)
    for k,(i,j,z) in (('column',(m,n,coeff)),('row',(n,m,trans))):
        with (out/f'fixed-{k}-pivots.jsonl').open('wb') as o:
            subprocess.run([str(rank),str(i),str(j),str(z), '1'],stdout=o,check=True,
                env={**os.environ,'FK_RANK_PIVOTS':'1'})
    plan(out)
    R=load(out/'common-pivots.json')
    assert R['rank']==load(out/'coeff-rank.json')['rank']
    c=R['pivot_columns'];r=R['pivot_rows']
    square=source[np.ix_(c,r)].T
    det=determinant(square,p)
    assert det
    rr,cc=(out/f'fixed-{d}-pivots.jsonl' for d in ('row','column'))
    assert len(pivots(rr)[1])==len(pivots(cc)[1])==len(square)
    put(out/'common-pivots-audit.json',dict(prime=p,rank=len(square),unit_minor_det=det,
        pivot_sha256=sh(out/'common-pivots.json'), transpose_sha256=sh(trans),
        coefficient_sha256=sh(coeff), independent_minor_replay=True))
    trans.unlink()


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    a.add_argument('rank',type=Path)
    run(**vars(a.parse_args()))
