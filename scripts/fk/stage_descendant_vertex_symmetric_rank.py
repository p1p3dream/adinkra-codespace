#!/usr/bin/env python3
"""Stage the degree slices of the exact vertex-support test for trace-free TR."""

import argparse
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from check_descendant_literal_origin_mass_shell import shift
from identify_descendant_covariant_second_rows import projector
from solve_descendant_global_origin import Global, sha
from solve_descendant_prolongations import Q


def stage(g, d, p):
    priors=list(combinations_with_replacement(range(11),d-1))
    monomials=list(combinations_with_replacement(range(11),d))
    columns={inds:11*i for i,inds in enumerate(monomials)}
    pairs=[(a,b) for a in range(11) for b in range(a,11)]
    ids={x:i for i,x in enumerate(pairs)}
    mat=np.zeros((len(priors)*len(pairs)+len(monomials),11*len(monomials)),dtype='<u2',order='F')
    project, include_gamma = projector(g)
    assert all(g.bs[i] == (g.gx[0] ^ g.gx[i]) for i in range(11))
    # Gamma-symmetric input dies. In particular the degree-1 symbol does
    # not depend on how the gamma trace of the input X was split off.
    for j in range(11):
        for s in range(32):
            assert not project(include_gamma({(1<<j,s):Q(1)}))
    for i, prior in enumerate(priors):
        tag=shift(g,prior)
        for b in range(11):
            mon=tuple(sorted((*prior,b)))
            off=columns[mon]
            for a in range(11):
                s=tag ^ g.bs[b] ^ g.gx[a]
                x=project({(*sorted((a,b)),s):Q(2 if a==b else 1)})
                for (j,k,out),v in x.items():
                    assert out==(tag^g.gx[0]^g.gx[j]^g.gx[k])
                    r=i*len(pairs)+ids[j,k]
                    c=off+a
                    mat[r,c]=(int(mat[r,c])+v.numerator*pow(v.denominator,-1,p))%p
    for i,mon in enumerate(monomials):
        r=len(priors)*len(pairs)+i
        s=shift(g,mon)
        for a in range(11):
            t,z=g.g[a][s ^ g.gx[a]]
            assert t==s
            mat[r,11*i+a]=z%p
    return mat


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--degree',type=int,choices=(1,2,3,4),required=True)
    p.add_argument('--prime',type=int,choices=(257,509),required=True)
    a=p.parse_args()
    g=Global(json.loads(a.fixture.read_text()))
    mat=stage(g,a.degree,a.prime)
    raw=mat.tobytes(order='F')
    a.out.write_bytes(raw)
    meta=dict(schema='11d-descendant-symmetric-vertex-rank-stage-v1',degree=a.degree,prime=a.prime,
              fixture_sha256=sha(a.fixture),operand_sha256=sha256(raw).hexdigest(),rows=mat.shape[0],
              columns=mat.shape[1],matrix_order='column-major-u16')
    a.out.with_suffix('.json').write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')
    print(json.dumps(meta),flush=True)


if __name__=='__main__':
    main()
