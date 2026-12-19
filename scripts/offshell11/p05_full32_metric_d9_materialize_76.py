#!/usr/bin/env python3
"""Bind the new 76-row unit to a literal carry and seed the disjoint next panel."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_single_transverse75 import (
    A,B,J,N,P,Q,TARGET,ERRORS,inputs,Dual,load_fixed,T,F,S,Compressed,mix,left_transpose)
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_d9_alternative_final75 import LAMBDA,D,A75,V,P75
from p05_full32_metric_d9_fold_64_66 import E

SEAL='5105fae623e3935a94c7311445583dd007bcea885b892a7e412aef24d8dc2929'
LEDGER='79642a5638bbf8d74967d187b3135ce0597a330c702b0497d7ddefd121301097'
NEXT_IDS=[(S,'22000',0),P75,V,(F,'31110',1,0,'full')]
# Preserve previous column order used by the folded certificate.
NEXT_IDS[1:3]=[V,P75]
START=42
END=80
NEWU=57032
CELL_LIMIT=2_000_000


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    d=Q.DOC/'p05_full32_metric_d9_genuine_fused_left1_31110-20261203'
    h=d.with_suffix('.json');l=d.with_name(d.name+'-ledger.json')
    assert (N.W.digest(h),N.W.digest(l))==(SEAL,LEDGER)
    cert=A.load(h)
    assert cert['natural_unit76']==NEWU and cert['new_pivot']==list(NEXT_IDS[-1])
    old,b,m,ma=load_fixed()
    assert old['common_unit']==m['carried_basis']['unit']==61020
    raw={tuple(k):{42+j:x for j,x in enumerate(v) if x is not None} for k,v in b['raw_cache']}
    words,y=inputs()
    out=dict(schema='p05-d9-materialized-76-v1',parent_proof=SEAL,stop=76,chart_sha256=B.CHART,
             target_sha256=TARGET,old_unit=61020,folded_unit76=NEWU,new_ids=NEXT_IDS,
             panel_passed_by_unit=False,shared_right_columns=[],literal_reads=[],
             no_source_or_top_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   raw_cache=[(k,[v.get(i) for i in range(START,END)]) for k,v in raw.items()])
        s=a.out.with_suffix('.tmp');s.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        s.replace(a.out)
    save()
    attempt=()
    next_issues=[]
    reader=Dual([],np.empty((0,0),dtype=np.int64),lambda _:None,check_left=False).reader
    ids,ip,Tc,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[i] for i in ip]
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    try:
        for key in NEXT_IDS:
            attempt=('prep shared right',key)
            kind,name=key[:2]
            ws=[j for j in range(START,END) if j not in raw.get(key,{})]
            assert ws
            f,lo,hi,n=reader.high(kind,name)
            h=tuple(map(int,name))
            mode=key[-1] if len(key)==5 else 'direct'
            lit=[words[j] for j in ws]
            pp=E.packets(f,lit) if mode=='direct' else Q.packets(f,True,lit)+Q.packets(f,False,lit)
            assert sum(len(r[3])+len(r[4]) for r in pp)<=CELL_LIMIT,('literal packet live entries',key)
            q,src=compress(pp,h,emit=True,nrows=len(ws))
            del pp
            pre=sum(q['arithmetic_work'])
            assert pre<Q.CAP
            base=[(0,w,w,dict(poly),{},()) for w,poly,v in src]
            plan=Q.FactoredPlan(f,h,{r[2] for r in base})
            i,j=(key[2],key[3]) if len(key)>3 else divmod(key[2],len(hi))
            v=hi[j];norm=None;change=None
            if kind==T and mode!='direct':
                i0=n['copy_normalization']
                change=Q.T.inverse(np.asarray(i0['change_matrix'],dtype=np.int64))[j]
                if j:v=mix(hi,change)
                norm=int(i0['original_highest_copy_gram'][j][j])
            elif kind==F:
                norm=n['copy_normalization']['unit_norms'][j]
            if kind==S:
                rhs,rr=Q.scalar_right(f,plan,v,base,Q.CAP-pre)
            elif mode=='direct' and int(name[0])>2:
                rhs,rr=B.factored_read_right(f,plan,v,base,Q.CAP-pre,weyl_form=B.S.weyl)
            else:
                rhs,rr=B.S.full_right(f,plan,v,base,Q.CAP-pre)
            if norm is not None:
                assert rr['norm_inverse']==pow(norm,-1,P)
            charged=pre+rr['moves']
            out['shared_right_columns'].append(dict(id=key,rows=ws,compression=q,pre_moves=pre,shared_right=rr,
                    norm=norm,normalization=n,raw_from_orthogonal=None if change is None else change.tolist(),
                    abstract_gram_work=plan.work))
            save()
            for pos,row in enumerate(ws):
                attempt=('literal exterior with shared right',key,row)
                pk=[(0,w,w,{},dict(e[pos]),()) for w,q0,e in src]
                re={j:{k:v for k,v in b0.items() if pk[k][4]} for j,b0 in rhs.items()}
                try:
                    z,c=left_transpose(f,plan,[lo[i]],pk,{j:k for j,k in re.items() if k},Q.CAP-charged)
                except ERRORS as e:
                    if row<76:raise
                    next_issues.append(dict(id=key,row=row,detail=repr(e)))
                    break
                val=raw.setdefault(key,{})
                assert row not in val and charged+c['moves']<=Q.CAP
                val[row]=z[0]
                out['literal_reads'].append(dict(id=key,row=row,value=z[0],left=c,
                      normalized_shared_right=True,single_transaction_moves=charged+c['moves']))
                save()
                print(key,row,z[0],flush=True)
        out['later_rows_preload_blockers']=next_issues
        save()
        carry=m['carried_basis']
        piv=list(map(tuple,carry['kernel_pivots']))
        G=np.asarray(carry['corrected_kernel_square'],dtype=np.int64)
        assert J.determinant(G,P)*8949%P==61020
        def col(k,jj):
            y=np.asarray([raw[k][i] for i in jj],dtype=np.int64)
            for i in np.flatnonzero(tau(k)):
                y=(y-int(tau(k)[i])*np.asarray([raw[top[i]][j] for j in jj],dtype=np.int64))%P
            return y
        M=np.asarray([col(k,list(range(42,76))) for k in piv+NEXT_IDS],dtype=np.int64).T
        assert np.array_equal(M[:30,:30],G)
        L=M[30:,:30]@Q.T.inverse(G)%P
        assert L.tolist()==b['old_row_elimination']
        R=(M[30:,30:]-L@M[:30,30:])%P
        assert R[:,0].tolist()==[0,0,57847,0]
        assert R[0,1]==21091 and (R[3,1]-D*R[1,1])%P==62939
        assert R[0,2]==0 and R[1,2]==56144 and (R[3,2]-D*R[1,2])%P==0
        assert (R[3,3]-D*R[1,3]-LAMBDA*R[0,3])%P==4563
        assert J.determinant(M,P)*8949%P==NEWU
        d0=np.r_[np.zeros(30,dtype=np.int64),b['residual_after_old_witness']]
        delta=Q.T.inverse(M)@d0%P
        assert np.array_equal(M@delta%P,d0)
        change=sum((int(c)*tau(k) for c,k in zip(delta,piv+NEXT_IDS,strict=True)),
                   start=np.zeros(42,dtype=np.int64))%P
        c0=np.r_[np.asarray(carry['kernel_coefficients'],dtype=np.int64),np.zeros(4,dtype=np.int64)]
        t=(np.asarray(carry['btop'],dtype=np.int64)-change)%P
        out.update(panel_passed_by_unit=True,projected_4by4=R.tolist(),actual_bottom_delta=d0.tolist(),
                   correction_delta=delta.tolist(),raw_top_delta=(-change%P).tolist(),
                   carried_basis=dict(unit=NEWU,kernel_pivots=piv+NEXT_IDS,
                      corrected_kernel_square=M.tolist(),kernel_coefficients=((c0+delta)%P).tolist(),
                      btop=t.tolist(),raw_cache=[(k,[v.get(i) for i in range(START,END)]) for k,v in raw.items()]))
    except ERRORS as exc:
        out['blocker']=dict(stage=attempt,detail=repr(exc))
    save()


if __name__=='__main__':
    main()
