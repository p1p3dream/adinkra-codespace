"""Bind the full six-probe Schur square and its signed three-rank consequence."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
             '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    tr,th=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json')
    tm,thm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',
                tr['witness_matrix_sha256'])
    sf,_,_,refs=bind()
    rr=list(range(14)); args=[]
    for i,(d,ty,cr,esc) in enumerate(zip(sf,TYPES,w['individual'],r['cases'])):
        rem=sorted(set(range(30))-set(d['rows'])); ix={k:j for j,k in enumerate(rem)}
        U=mf(14,6,cr['chiral_free_probes'])
        Bext=mf(16,6,cr['base_cross_probes'])
        B=Bext.extract(rr,list(range(6)))
        assert Bext==d['L']*B
        raw=tm['blocks'][ty]
        base=da(U)*mf(30,30,raw['base']).extract(rem,rem)*U
        assert base==da(B)*d['Si']*B
        coeff={}
        for ij,col,v in raw['transfer']:
            j,k=divmod(ij,30)
            if j in ix and k in ix:
                coeff.setdefault(tm['selected_high_rows'][col],{})[ix[j],ix[k]]=s.sympify(v)
        nonzero={}
        for j,z in coeff.items():
            X=da(U)*dm(s.SparseMatrix(14,14,z))*U
            if not X.is_zero_matrix:
                nonzero[j]=X
        inv=cr['invisible_rows']
        act=[[296+20*k+l for l in inv] for k in inv]
        assert set(nonzero)=={j for x in act for j in x}
        C0,C1=[mf(3,14,mm)*U for mm in cr['visible_invisible_factor_coefficients']]
        cond=[C0,C1]
        for a0 in range(2):
            for b0 in range(2):
                def row(X,j):
                    return X.extract([j],list(range(6)))
                expected=zeros(6,6)
                for j,weight in enumerate((4,2,4)):
                    expected-= (da(row(cond[a0],j))*row(cond[b0],j)).scalarmul(s.Rational(1,weight))
                assert expected==nonzero[act[a0][b0]]
                ref=dm(s.SparseMatrix(6,6,{(2*k+a0,2*k+b0):-s.Rational(1,2) for k in range(3)}))
                assert expected==ref
        A,B0=[mf(6,4,M) for M in esc['outer_maps']]
        assert A.hstack(B0).rank()==6
        args.append(dict(isotype=ty,probe_base=entries(base),invisible_rows=inv,
                         invisible_bottom_coefficients={str(j):entries(X) for j,X in nonzero.items()},
                         channel_coefficients=[entries(C0),entries(C1)]))
    rec=dict(schema='p05-rank-three-full-six-probe-Schur-square-v1',**refs,
             source_forced_escape_sha256=h,source_joint_transfer_sha256=th,
             source_joint_matrix_sha256=thm,source_cross_matrix_sha256=wh,checks=args,
             graph_rank_budget='s_hat<=2 on the 22-square; equality forces core zero on the seven-dimensional joint mismatch kernel',
             double_zero_core_two='s_hat=2; outer core inertia (1,1); middle-escape gives outer raw residual rank 1, outer-escape gives rank 2',
             scope='rank three, fixed c=0. Does not exclude the remaining mixed outer-core branch or determine full tensor rank.')
    blob=(json.dumps(rec,indent=2)+'\n').encode();a.out.write_bytes(blob);print(sha256(blob).hexdigest())


if __name__=='__main__':
    main()
