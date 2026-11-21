#!/usr/bin/env python3
"""Compile folded cubic metric, Clifford trace and scalar Hessian tests."""
import argparse
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_cubic_corank_one import check_insertion, euler, fixture_cubic
from seal_corrected_line_cubic_hessian import fixtures
from seal_corrected_line_generic_cubic_origin import CUBIC, N, P, SIG, coo, cols, sha, tensor
from seal_corrected_line_perazzo_family import example
from solve_descendant_prolongations import axpy


S = 32
SPATIAL = tuple(range(1, N))
PAIRS = tuple(combinations_with_replacement(SPATIAL, 2))
NM = N * len(PAIRS) * S
NB = N * len(SPATIAL) * S


def emit(out, x):
    out.write_text(json.dumps(x, sort_keys=True, indent=2) + '\n')


def monomials(d):
    return [k for k in combinations_with_replacement(range(N), d) if k.count(0) <= 1]


def null_multiply(k, a):
    m = tuple(sorted((*k, a)))
    if m[:2] != (0, 0):
        yield m
    else:
        for b in SPATIAL:
            yield tuple(sorted((*m[2:], b, b)))


def scalar(C, d):
    source, dest = monomials(d), monomials(d + 1)
    ix = {k: i for i, k in enumerate(dest)}
    A = []
    for k, m in product(range(N), source):
        v = {}
        for a, i in product(range(N), range(N)):
            c = int(C[i, a, k])
            if c:
                axpy(v, {i*len(dest)+ix[t]: 1 for t in null_multiply(m, a)}, c)
        A.append(v)
    return N*len(dest), A


def folded(C, g):
    ix = {k: i for i, k in enumerate(PAIRS)}
    M, E, R = [], [], []
    two = {m: i for i, m in enumerate(sorted((1<<a)|(1<<b) for a in range(N) for b in range(a+1, N)))}
    for k, b, s in product(range(N), SPATIAL, range(S)):
        v = {}
        for a in SPATIAL:
            t, cs = g[a][s]
            u, ct = g[0][t]
            factor = int(SIG[0]*SIG[a])*cs*ct
            for i in range(N):
                base = (i*len(PAIRS)+ix[tuple(sorted((a,b)))])*S
                axpy(v, {base+s: int(C[i,a,k])}, 1)
                axpy(v, {base+u: int(C[i,0,k])*factor}, 1)
        rv, ev = {}, {}
        for i in range(N):
            if i == b or not C[i,0,k]:
                continue
            m = (1<<i)|(1<<b)
            c = -int(C[i,0,k]) * (1 if i < b else -1)
            axpy(rv, {S*two[m]+s: c}, 1)
            for (u,t), x in euler(g, {(m,s): c}).items():
                assert u.bit_count() == 1
                axpy(ev, {S*(u.bit_length()-1)+t: x}, 1)
        M.append(v)
        E.append(ev)
        R.append(rv)
    return M, E, R


def append(A, B, rows):
    return [{**v, **{r+rows:c for r,c in w.items()}} for v,w in zip(A,B,strict=True)]


def one_cubic_control(C, g, M, E, R):
    # Independently reconstruct the 32 nongradient fields in B coordinates
    # after removing the actual literal gradient, not just on the quadric.
    assert np.array_equal(C, fixture_cubic())
    ix = lambda k,b,s: (k*len(SPATIAL)+b-1)*S+s
    euler_rows = set()
    for s in range(S):
        v = {}
        t, c = g[0][s]
        for b in SPATIAL:
            q, a = g[b][s]
            v[ix(0,b,q)] = int(SIG[b])*a
            v[ix(b,b,t)] = -int(SIG[0])*c
        out = []
        for A in (M,E,R):
            res = {}
            for j, a in v.items():
                axpy(res, A[j], a)
            out.append(res)
        m,e,r = out
        assert not m and r and e
        witness = [k for k in e if k//S == 1]
        assert len(witness) == 1 and witness[0] not in euler_rows
        euler_rows.add(witness[0])
    assert len(euler_rows) == S
    return S


def cases():
    return {'dense':tensor()[0], 'corank_one':fixture_cubic(),
            'split_6_5':example(), **{k:v[0] for k,v in fixtures().items()}}


def read_cubic(path):
    x = json.loads(path.read_bytes())
    if not isinstance(x,list) or len(x) != len(CUBIC) or any(
            type(c) is not int or abs(c) >= 2**31 for c in x):
        raise ValueError('expected 286 integer entries in lexicographic sorted-triple order, abs(c) < 2**31')
    C = np.zeros((N,N,N),dtype=np.int64)
    for k,c in zip(CUBIC,x,strict=True):
        for t in set(permutations(k)):
            C[t] = c
    return C


def stage(fixture, out, cubic=None):
    out.mkdir(parents=True, exist_ok=True)
    g = json.loads(fixture.read_bytes())['gamma_columns']
    check_insertion(g)
    for i,j,s in product(range(N),range(N),range(S)):
        u,a = g[j][s]
        v,b = g[i][u]
        t,c = g[i][s]
        w,d = g[j][t]
        assert v == w and a*b+c*d == (2*int(SIG[i]) if i==j else 0)
    result = {}
    for k,C in (cases() if cubic is None else {'explicit':read_cubic(cubic)}).items():
        rows_1,Q1 = scalar(C,1)
        rows_2,Q2 = scalar(C,2)
        M,E,R = folded(C,g)
        count = one_cubic_control(C,g,M,E,R) if k=='corank_one' else 0
        tests = {'syzygy_1':(rows_1,Q1), 'syzygy_2':(rows_2,Q2), 'metric':(NM,M),
                 'plus_euler':(NM+N*S,append(M,E,NM)),
                 'plus_curl':(NM+N*S+55*S,append(append(M,E,NM),R,NM+N*S))}
        if cubic is not None:
            tests['catalecticant'] = (N,cols(C.reshape(N,-1)))
        shapes = {t:coo(out/f'{k}-{t}.coo',A,m) for t,(m,A) in tests.items()}
        result[k] = dict(cubic=[int(C[j]) for j in CUBIC], independent_metric_kernel=count,
                         shapes=shapes)
    emit(out/'manifest.json',dict(schema='11d-cubic-folded-rarita-stage-v1', prime=P,
         gamma_fixture_sha256=sha(fixture), degree_one_columns=N*N, degree_two_columns=N*65,
         folded_columns=NB, cases=result))


def seal(fixture, path, gpu, out):
    stage = json.loads(path.read_bytes())
    rank = json.loads(gpu.read_bytes())
    assert rank['manifest_sha256'] == sha(path)
    assert stage['gamma_fixture_sha256'] == sha(fixture)
    assert set(stage['cases']) == set(rank['cases']) == set(cases())
    result = {}
    for k,C in cases().items():
        a,b = stage['cases'][k],rank['cases'][k]
        assert a['cubic'] == [int(C[j]) for j in CUBIC]
        for t,d in a['shapes'].items():
            r = b[t]
            assert [r['rows'],r['columns'],r['input_sha256'],r['prime']] == [
                d['rows'],d['columns'],d['sha256'],P]
        dims = {t:b[t]['columns']-b[t]['rank'] for t in b}
        assert dims['metric'] == a['independent_metric_kernel']
        assert dims['plus_euler'] == dims['plus_curl'] == 0
        result[k] = dict(characteristic_zero_metric_kernel_mod_gradients=dims['metric'],
             characteristic_zero_coupled_euler_kernel_mod_gradients=0,
             degree_one_syzygy_characteristic_zero_upper_bound=dims['syzygy_1'],
             degree_two_syzygy_characteristic_zero_upper_bound=dims['syzygy_2'])
    emit(out,dict(schema='11d-cubic-folded-rarita-control-seal-v1',
         scope='Ordinary target controls on the five specified cubics; no source lift is inferred.',
         source_files_sha256={k:sha(v) for k,v in dict(fixture=fixture,stage=path,gpu=gpu).items()},
         cases=result))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('stage')
    for k in ('fixture','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--cubic',type=Path)
    b=sub.add_parser('seal')
    for k in ('fixture','path','gpu','out'):
        b.add_argument(k,type=Path)
    x=vars(p.parse_args())
    (stage if x.pop('mode')=='stage' else seal)(**x)
