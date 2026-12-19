"""Literal coupled rank-one t=0 metric elimination by a compensated channel."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_rank3_border_readout import bind_side, square
from p05_doublet_carrier_rank3_saturated import hblocks
from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm

WEIGHT=(4,2,4)


def recover_t0(L,G):
    """Necessary candidate X with no root solve, on all nonzero rank-one L."""
    assert L.shape==(2,9) and L.rank()==1 and G==da(G)
    p,j=next(iter(sorted(L.to_dok())))
    a,r=divmod(j,3)
    b=next(k for k in range(3) if k!=a)
    nb=list(range(3*b,3*b+3))
    q=L.extract([p],nb).scalarmul(L.domain.one/L[p,j].element)
    R=dm(s.SparseMatrix(9,3,{(3*b+k,k):1 for k in range(3)}))
    col=dm(s.SparseMatrix(9,1,{(j,0):1}))
    R-=col*q
    assert (L*R).is_zero_matrix
    F=da(R)*G*R
    Q=da(q)*q
    d=G.domain.from_sympy(s.Rational(1,WEIGHT[b]))+Q[r,r].element/WEIGHT[a]
    assert d.x>0 and not d.y
    x=F[r,r].element/d
    X=(F-Q.scalarmul(x/WEIGHT[a])).scalarmul(WEIGHT[b])
    assert X==da(X) and X[r,r].element==x
    return X,dict(graph_pivot=[p,j],compensated_channel=b,denominator=str(G.domain.to_sympy(d)))


def graph_chart(U,side,rs):
    """Keep literal projective line coordinates, including the infinity point."""
    _,L,_,_=side
    if rs==0:
        return dict(rank=0)
    assert rs==1
    p,j=next(iter(sorted(L.to_dok())))
    line=L.extract([0,1],[j]).scalarmul(L.domain.one/L[p,j].element)
    assert p in (0,1)
    return dict(rank=1,readout_line=entries(da(line)),finite_patch=p==0)


def review(U,k):
    if U.shape!=(20,3) or U.rank()!=3 or not U.extract([0,1,18,19],[0,1,2]).is_zero_matrix:
        raise ValueError('expected a genuine rank-three visible factor')
    sf,_,_,_=bind()
    sides=[bind_side(d,U) for d in sf]
    ranks=[L.rank() for _,L,_,_ in sides]
    if ranks[k]!=1 or max(ranks)>1:
        raise ValueError('the selected side must have rank one and neither side may exceed one')
    V,L,Si,_=sides[k]
    X,b= recover_t0(L,da(V)*Si*V)
    out=dict(selected_zero_core_side=TYPES[k],same_inverse_metric=entries(X),recovery_patch=b,
             inverse_metric_nonsingular=bool(X.det()),tensors=[])
    for i,(d,l) in enumerate(zip(sides,ranks)):
        V,L,Si,_=d
        N=L.nullspace(divide_last=True).transpose()
        assert N.shape==(9,9-l)
        C=da(N)*(hblocks(X)-da(V)*Si*V)*N
        ok=C.rank()==0 if i==k else C.rank()<=4-2*l
        info=dict(isotype=TYPES[i],**graph_chart(U,d,l),restricted_core_rank=C.rank(),
                  required_restricted_rank_cap=(0 if i==k else 4-2*l),rank_gate_passes=ok)
        if X.det():
            info['actual_square_rank']=square(V,L,Si,X).rank()
        out['tensors'].append(info)
    out['square_tests_only']=True
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--factor',type=Path,help='literal 20-by-3 Gaussian-rational sparse factor triples')
    p.add_argument('--zero-core-side',type=int,choices=(0,1),default=0)
    a=p.parse_args()
    _,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
             '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    _,k=read('p05_doublet_carrier_rank3_small_defect_metric-20261202.json',
             'ad579354995b414122d4be96ab4ba8152c40451c9187ae71771a417f0a629590')
    out=dict(schema='p05-coupled-rank-three-t0-rational-gate-v1',atlas_sha256=h,
             source_small_defect_metric_sha256=k,
             scope='exact algebraic elimination on actual candidate input, with no new candidate or sampled runtime controls',
             normal_form='Q=compensator channel restriction gives X00 from a positive scalar denominator and all X from one 3x3 Gram')
    if a.factor:
        b=a.factor.read_bytes()
        out['factor_sha256']=sha256(b).hexdigest()
        out['literal_factor_result']=review(mf(20,3,json.loads(b)),a.zero_core_side)
    v=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(v);print(sha256(v).hexdigest())


if __name__=='__main__':
    main()
