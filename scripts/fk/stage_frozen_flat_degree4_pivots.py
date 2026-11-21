#!/usr/bin/env python3
"""Select an exact PBW28 normalization from actual sampled literal rows."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from seal_frozen_flat29_degree3 import determinant


def pivots(rank, rows, columns, payload, prime, evidence):
    data = subprocess.check_output(
        [str(rank.resolve()), str(rows), str(columns), str(payload), '1'],
        env={**os.environ, 'FK_RANK_PIVOTS': '1'},
    )
    r, ids = map(json.loads, data.splitlines())
    assert (r['rows'], r['columns'], r['prime']) == (rows, columns, prime)
    assert r['rank'] == len(ids) and ids == sorted(set(ids))
    assert all(0 <= j < columns for j in ids)
    evidence.write_bytes(data)
    return ids


def run(sample, rank, out):
    out.mkdir(parents=True, exist_ok=True)
    src = sample/'sample-result.json'
    s = load(src)
    p, n, m = (s[k] for k in ('prime', 'columns', 'literal_sample_rows'))
    assert s['source_momentum_degree'] == 4 and s['independent_direct_cuda_control']['all_entries_match']
    r = s['ranks']['coeff']['rank']
    assert r == s['ranks']['augmented']['rank']
    plan = sample/'planned-rows.json'
    assert sh(plan) == s['input_sha256']['plan']
    P = load(plan)
    assert len(P['pivot_rows']) == m and P['selection_is_literal_not_sketch']
    coeff = sample/'coeff.u16c'
    assert sh(coeff) == s['input_sha256']['coefficients']
    A = np.memmap(coeff, dtype='<u2', mode='r', shape=(n, m))
    cfile = out/'column-pivots.jsonl'
    rfile = out/'sample-row-pivots.jsonl'
    cols = pivots(rank, m, n, coeff, p, cfile)
    assert len(cols) == r
    trans = out/'selected-columns-transpose.u16c'
    with trans.open('wb') as f:
        for j in range(0, m, 1024):
            np.ascontiguousarray(A[cols, j:j+1024].T).tofile(f)
    rows = pivots(rank, r, m, trans, p, rfile)
    assert len(rows) == r
    B = np.ascontiguousarray(A[np.ix_(cols, rows)].T, dtype='<u2')
    d = determinant(B, p)
    assert d
    square = out/'literal-square.u16'
    B.tofile(square)
    f = out/'common-pivots.tmp.json'
    put(f, dict(
        prime=p, imag=s['imag'], rank=r, sample_shape=[m, n],
        sample_row_indices=rows, pivot_columns=cols,
        pivot_rows=[P['pivot_rows'][i] for i in rows],
        source_blocks=s['source_blocks'], sampled_rows_sha256=sh(plan),
        source_sample_sha256=sh(src), unit_minor_det=d,
        independent_minor_replay=True, square_sha256=sh(square),
        raw_pivots_sha256={z.name:sh(z) for z in (cfile, rfile)}))
    f.replace(out/'common-pivots.json')
    trans.unlink()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ('sample', 'rank', 'out'):
        parser.add_argument(field, type=Path)
    run(**vars(parser.parse_args()))
