#!/usr/bin/env python3
"""Bind an exact global vertex bound for the unchanged physical descendant."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from solve_descendant_global_origin import Global, sha
from solve_descendant_prolongations import Q, axpy, echelon
from verify_primitive_curvature_local_resolution import clifford, slash, wedge


def pbw_and_trace_checks(fixture):
    g=Global(fixture)
    translations=echelon({v:Q(c) for v,c in enumerate(row) if c}
                         for a in range(32) for row in g.b[a])
    assert len(translations)==11
    closed_basis=[tuple(int(a==b) for a in range(11)) for b in range(11)]
    T=lambda v:clifford(g.g,v,False)
    W=lambda v:clifford(g.g,v,True)
    def checks(a,b,psi):
        R=wedge(b,psi)
        X=T(R)
        tr=T(X)
        X0=dict(X)
        axpy(X0,W(tr),Q(-1,11))
        assert not T(X0)
        # All listed identities are homogeneous quadratic in p, so the
        # polarized sum below checks every commuting momentum coefficient.
        r1=slash(g.g,a,R)
        axpy(r1,wedge(a,X),-1)
        r2=slash(g.g,a,tr)
        axpy(r2,wedge(a,X,True),-2)
        r3=slash(g.g,a,tr)
        axpy(r3,wedge(a,X0,True),Q(-22,9))
        return r1,r2,r3
    count=0
    for j,a in enumerate(closed_basis):
        for k in range(j,11):
            b=closed_basis[k]
            for i in range(11):
                for s in range(32):
                    psi={(1<<i,s):Q(1)}
                    left=checks(a,b,psi)
                    right=checks(b,a,psi)
                    for x,y in zip(left,right,strict=True):
                        axpy(x,y,1)
                        assert not x
                    count+=1
    return {'all_spinor_two_form_clifford_identity_columns':count,
            'central_translation_coefficient_rank':len(translations),
            'translation_covariance_replay':g.covariance()}


def digest(path):
    with path.open('rb') as f:
        h=sha256()
        for b in iter(lambda:f.read(1<<20),b''):
            h.update(b)
    return h.hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('fixture',type=Path)
    ap.add_argument('replay',type=Path)
    a=ap.parse_args()
    w=a.replay
    fs=sha(a.fixture)
    second=json.loads((w/'second.json').read_text())
    cov=json.loads((w/'covariant-pR.json').read_text())
    assert second['fixture_sha256']==cov['fixture_sha256']==fs
    assert second['second_auxiliary_rank']==2200 and second['second_raw_residual_rank']==165
    assert second['full_pR_rank']==220
    assert cov['basis_sha256']==sha(w/'linear-pR.json')
    assert cov['gamma_traceless_symmetric_rows_in_span'] and cov['recovered_full_row_space']
    assert cov['gamma_traceless_symmetric_rank_mod_closure']==55
    ranks=[]
    for degree in range(1,5):
        n=11*comb(10+degree,degree)
        m=66*comb(9+degree,degree-1)+comb(10+degree,degree)
        for p in (257,509):
            tag=f'sym-d{degree}-p{p}'
            stage=json.loads((w/(tag+'.json')).read_text())
            gpu=json.loads((w/(tag+'-gpu.json')).read_text())
            assert stage['fixture_sha256']==fs and stage['degree']==degree
            assert (stage['rows'],stage['columns'],stage['prime'])==(gpu['rows'],gpu['columns'],gpu['prime'])==(m,n,p)
            assert stage['operand_sha256']==digest(w/(tag+'.u16c'))
            assert gpu['rank']==[66,671,3136,11011][degree-1]
            ranks.append(dict(degree=degree,rows=m,columns=n,prime=p,rank=gpu['rank'],
                              operand_sha256=stage['operand_sha256']))
    rawq=json.loads((w/'qR-literal.json').read_text())
    assert rawq['proof']['independent_unproved_combinations_all_32_sectors']==1760
    checked=pbw_and_trace_checks(json.loads(a.fixture.read_text()))
    print(json.dumps(dict(schema='11d-unchanged-descendant-global-vertex-support-bound-v1',fixture_sha256=fs,
        input_sha256={f:sha(w/f) for f in ('second.json','linear-pR.json','covariant-pR.json','qR-literal.json')},
        exact_clifford_checks=checked,device_ranks=ranks,
        full_column_rank_at_degree=4,
        vertex_ideal_annihilation={'trace_free_TR':4,'p_squared_R_psi':2,'p_squared_G_4':3},
        scope='Exact consequences of the unchanged descendant and ordinary literal curls over any central coefficient module with the pinned derivative algebra. Does not prove that p^2 kills the unsaturated origin class.'),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
