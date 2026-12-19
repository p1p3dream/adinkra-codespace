#!/usr/bin/env python3
"""Read fresh top-kernel columns in the two new-row Schur directions."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_d9_momentum_orbit_join as J
import p05_full32_metric_d9_momentum_transpose_d2 as D
import p05_full32_metric_b8_traceless_shapovalov as H

P=J.P
Q=J.Q
S=J.S


def fold(packets,weights,k):
    out={}
    for i,w,h,q,e,g in packets:
        if not weights[i] or not q or not e:
            continue
        pivot=e[min(e)]
        inv=pow(pivot,-1,P)
        key=h,tuple(sorted((j,x*inv%P) for j,x in e.items()))
        ans=out.setdefault(key,{})
        for j,x in q.items():
            Q.B.push(ans,j,int(weights[i])*pivot*x)
    return [(k,h,h,q,dict(e),()) for (h,e),q in out.items() if q]


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('join_receipt',type=Path)
    a.add_argument('out',type=Path)
    z=a.parse_args()
    prior=J.A.load(z.join_receipt)
    col=prior['gauge_minor']['cols']
    A=np.array(prior['gauge_columns'],dtype=np.int64).T
    U=A[:6,col]
    assert J.determinant(U,P)==15196 and prior['gauge_minor']['rows']==list(range(6))
    Y=A[6:,col]@Q.T.inverse(U)%P
    assert not np.any((A[6:]-Y@A[:6])%P)
    requested=[Q.ROWS[i] for i in J.ROW_IDS]+J.WORDS
    weights=np.column_stack((-Y,np.eye(2,dtype=np.int64)))%P
    obj=dict(schema='p05-momentum-neworbit-Schur-v1',bound_join=Wdigest(z.join_receipt),
             baseline_minor=15196,baseline_row_coefficients=Y.tolist(),fresh=[],rank=0)
    candidates=(('22100',(0,)),('22200',(0,)),('22210',(0,)),('33100',(0,)))
    good=[]
    for name,which in candidates:
        used=0
        try:
            F,dir,proof,_=D.families(name)
            h=tuple(map(int,name))
            E,R=H.read_highs(dir,h,F,proof)
            allp=Q.packets(F,True,words=requested)+Q.packets(F,False,words=requested)
            pp=[x for k in range(2) for x in fold(allp,weights[k],k)]
            plan=Q.FactoredPlan(F,h,{r[2] for r in pp})
            for j in which:
                values,s=J.reads(F,plan,E,R[j],pp,S.full_right,Q.CAP-used)
                used+=s['total_moves']
                obj['fresh'].append(dict(family=name,right=j,cols=values,work=s,packets=len(pp)))
                good.extend((name,i,j,y) for i,y in enumerate(values))
                obj['rank']=Q.B.minor(np.array([a[3] for a in good]).T)['rank']
                obj['schur_columns']=good
                print(name,j,values,obj['rank'],flush=True)
                if obj['rank']==2:
                    unit=Q.B.minor(np.array([a[3] for a in good]).T)
                    obj.update(schur_minor=unit,coupled_unit=8949*15196*unit['determinant']%P)
                    z.out.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
                    return
        except RuntimeError as e:
            print(name,'blocked',repr(e),flush=True)
            obj['fresh'].append(dict(family=name,blocker=repr(e)))
        z.out.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')


def Wdigest(path):
    return J.W.digest(path)


if __name__=='__main__':
    main()
