#!/usr/bin/env python3
"""Join two source-independent compact row pivots to the same genuine 50-row fibre."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json

import numpy as np

import p05_full32_metric_d9_momentum_orbit_join as J
import p05_full32_metric_d9_momentum_orbit_schur as Q0
import p05_full32_metric_d9_momentum_transpose_d2 as D
import p05_full32_metric_b8_traceless_shapovalov as H

A,Q,W,S=J.A,J.Q,J.W,J.S
P=Q.P
OUTER=[(0,1,2,3,5,6,17,20),(0,1,2,3,5,6,24,29)]
OLD_TOP=47199


def fold_read(F,rt,lt,h,words,weights,index,limit=Q.CAP):
    allp=Q.packets(F,True,words=words)+Q.packets(F,False,words=words)
    pp=[p for k in range(2) for p in Q0.fold(allp,weights[k],k)]
    plan=Q.FactoredPlan(F,h,{q[2] for q in pp})
    return J.reads(F,plan,lt,rt[index],pp,S.full_right,limit)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('baseline',type=Path)
    ap.add_argument('baseline_schur',type=Path)
    ap.add_argument('compact',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    st=monotonic()
    old=A.load(args.baseline)
    s=A.load(args.baseline_schur)
    c=A.load(args.compact)
    assert old['old_48']==J.O.BLOCK_SHA and s['bound_join']==W.digest(args.baseline)
    assert s['coupled_unit']==OLD_TOP
    assert sorted(c['modular_row_pivots']['rows'])==list(range(9))+[12]
    assert [tuple(c['words'][i]) for i in (8,12)]==OUTER
    U=np.array(old['gauge_columns'],dtype=np.int64).T[:6,old['gauge_minor']['cols']]
    assert J.determinant(U,P)==15196
    YB=np.array(s['baseline_row_coefficients'],dtype=np.int64)
    BH=np.array([s['schur_columns'][i][3] for i in s['schur_minor']['cols']],dtype=np.int64).T
    assert J.determinant(BH,P)==18556 and OLD_TOP==8949*15196*18556%P
    WA=[Q.ROWS[i] for i in J.ROW_IDS]
    WB=J.WORDS
    F=Q.B.Frame()
    pp={s:Q.packets(F,s=='active',words=OUTER) for s in ('active','radical')}
    D0=[A.residue(x) for x in J.promoted_column(OUTER)]
    E=[D0]
    transcript=[]
    stats={tuple(g['highest_weight']):g['stats'] for g in Q.DATA['modular_top']['scalar_top_blocks']}
    for h,s,ri,li in [((2,2,2,2,2),'active',0,[0]),((2,2,2,2,2),'radical',0,[0]),
                       ((2,2,2,1,1),'active',0,[0]),((2,2,1,1,1),'active',0,[0,1])]:
        meta=stats[h]
        L,lh=Q.high(F,h,'E',meta['highest_exterior'])
        R,rh=Q.high(F,h,'R',meta['highest_polynomial_spectator'])
        p=pp[s]
        plan=Q.FactoredPlan(F,h,{t[2] for t in p})
        vals,cost=J.reads(F,plan,[L[i] for i in li],R[ri],p,Q.scalar_right,Q.CAP)
        E.extend(vals)
        transcript.append(dict(type=h,projector=s,left=li,right=ri,cols=vals,work=cost,E_hash=lh,R_hash=rh))
    assert len(E)==6
    YC=np.array(E,dtype=np.int64).T @ Q.T.inverse(U)%P
    first_weights=np.column_stack((-YC,np.eye(2,dtype=np.int64)))%P
    prepared={}
    CH=[]
    for lab in ('22100','22200'):
        f,d,proof,_=D.families(lab)
        h=tuple(map(int,lab))
        lt,rt=H.read_highs(d,h,f,proof)
        prepared[lab]=f,h,lt,rt
        col,cost=fold_read(f,rt,[lt[0]],h,WA+OUTER,first_weights,0)
        CH.extend(col)
        transcript.append(dict(type=lab,left=[0],right=0,role='existing Schur pivot',cols=col,work=cost))
    ch=np.array(CH,dtype=np.int64).T
    Z=ch @ Q.T.inverse(BH)%P
    weights=np.column_stack((-YC+Z@YB,-Z,np.eye(2,dtype=np.int64)))%P
    words=WA+WB+OUTER
    by=[]
    cols=[]
    out=dict(schema='p05-d9-common-50-plus-2-v1',compact=W.digest(args.compact),
             baseline=W.digest(args.baseline_schur),old_unit=OLD_TOP,new_rows=OUTER,
             old_gauge_new_values=E,yc=YC.tolist(),ch=ch.tolist(),z=Z.tolist(),
             initial_transcript=transcript,attempts=by,new_columns=cols,no_old_target_replay=True)
    for lab,ri,lis in [('22100',1,[0]),('22100',2,[0]),('22100',3,[0]),
                      ('22210',0,[0]),('33100',0,[0])]:
        try:
            if lab in prepared:
                f,h,lt,rt=prepared[lab]
                S.weyl=H.weyl
            else:
                f,d,proof,_=D.families(lab);h=tuple(map(int,lab))
                lt,rt=H.read_highs(d,h,f,proof)
            val,cost=fold_read(f,rt,[lt[i] for i in lis],h,words,weights,ri)
            by.append(dict(type=lab,left=lis,right=ri,cols=val,work=cost))
            cols.extend([lab,li,ri,k] for li,k in zip(lis,val,strict=True))
            m=Q.B.minor(np.array([r[3] for r in cols],dtype=np.int64).T)
            out['schur']=m
            print(lab,ri,val,m,flush=True)
            if m['rank']==2:
                out.update(coupled_unit=OLD_TOP*m['determinant']%P,seconds=monotonic()-st)
                args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
                return
        except RuntimeError as exc:
            by.append(dict(type=lab,right=ri,blocker=repr(exc)))
            print(lab,ri,repr(exc),flush=True)
        out['seconds']=monotonic()-st
        args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
