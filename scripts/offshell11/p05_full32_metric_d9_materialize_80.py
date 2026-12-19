#!/usr/bin/env python3
"""Bind the scalar final-axis gain to the literal natural 80-row carry."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_final80_direct_batch import A,B,N,P,Q,ERRORS,Dual,inputs
from p05_full32_metric_d9_final80_coverage_dual import fixed,fixed_q77,F
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_disjoint_panels import TARGET,J

NEW=[(F,'31110',1,j,'full') for j in (1,2,3)]+[('scalar','21111',0)]
START=42
END=80


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('direct',type=Path)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    gain=A.load(x.direct)
    assert gain['control_passed'] and gain['pivot']['id']==list(NEW[-1])
    assert gain['pivot']['corrected']==24255 and gain['unit80']==27220
    assert gain['coefficient']==60842 and 24255*60842%P==58748
    b,_,m,_=fixed()
    aq,q=fixed_q77()
    assert aq['retained_unit79']==gain['unit79']==20923
    raw={tuple(k):{START+j:t for j,t in enumerate(v) if t is not None} for k,v in b['raw_cache']}
    words,y=inputs()
    out=dict(schema='p05-d9-materialized-80-v1',stop=80,parent_proof=N.W.digest(x.direct),target_sha256=TARGET,
             chart_sha256=B.CHART,old_unit76=57032,old_unit79=20923,folded_unit80=27220,
             new_ids=NEW,panel_passed_by_unit=False,shared_right_columns=[],literal_reads=[],
             no_source_or_top_replay=True,cap=Q.CAP)
    def encode():
        return [(k,[v.get(i) for i in range(START,END)]) for k,v in raw.items()]
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,raw_cache=encode())
        s=x.out.with_suffix('.tmp')
        s.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        s.replace(x.out)
    save()
    stage='initial'
    R=Dual([],np.empty((0,0),dtype=np.int64),lambda _:None,check_left=False).reader
    ids,ip,Tc,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[i] for i in ip]
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    try:
        # Build the common packet compression for the three two-form right
        # copies once. Dense literal chart cells remain separately committed.
        for group in (NEW[:3],NEW[3:]):
            typ,name=group[0][:2]
            stage=('prep shared right',group)
            rows=sorted({r for k in group for r in range(START,END) if r not in raw.get(k,{})})
            assert rows
            f,lo,hi,n=R.high(typ,name)
            h=tuple(map(int,name))
            ws=[words[j] for j in rows]
            pp=N.E.packets(f,ws) if typ=='scalar' else Q.packets(f,True,ws)+Q.packets(f,False,ws)
            assert sum(len(r[3])+len(r[4]) for r in pp)<=2_000_000,('shared literal packet live entries',group)
            c,e=compress(pp,h,emit=True,nrows=len(rows))
            del pp
            moves=sum(c['arithmetic_work'])
            base=[(0,w,w,dict(pol),{},()) for w,pol,_ in e]
            plan=Q.FactoredPlan(f,h,{p[2] for p in base})
            for k in group:
                stage=('right coefficients for',k)
                i,j=(k[2],k[3]) if typ==F else divmod(k[2],len(hi))
                if typ==F:
                    rhs,s=B.S.full_right(f,plan,hi[j],base,Q.CAP-moves)
                    norm=n['copy_normalization']['unit_norms'][j]
                else:
                    rhs,s=Q.scalar_right(f,plan,hi[j],base,Q.CAP-moves)
                    norm=3042
                assert s['norm_inverse']==pow(norm,-1,P)
                pre=moves+s['moves']
                out['shared_right_columns'].append(dict(id=k,rows=rows,compression=c,pre_moves=moves,
                                                        proof=s,normalization=n,norm=norm))
                save()
                vals=raw.setdefault(k,{})
                for pos,row in enumerate(rows):
                    if row in vals:
                        continue
                    stage=('literal exterior',k,row)
                    pk=[(0,w,w,{},dict(ext[pos]),()) for w,_,ext in e]
                    sub={j:{t:l for t,l in a.items() if pk[t][4]} for j,a in rhs.items()}
                    vals0,l=left_transpose(f,plan,[lo[i]],pk,{j:a for j,a in sub.items() if a},Q.CAP-pre)
                    assert pre+l['moves']<=Q.CAP
                    vals[row]=vals0[0]
                    out['literal_reads'].append(dict(id=k,row=row,value=vals0[0],left=l,total_transaction=pre+l['moves']))
                    save()
        stage='natural determinant and substitution'
        ca=m['carried_basis']
        piv=list(map(tuple,ca['kernel_pivots']))
        G=np.array(ca['corrected_kernel_square'],dtype=np.int64)
        assert J.determinant(G,P)*8949%P==ca['unit']==57032
        def col(k):
            v=np.array([raw[k][i] for i in range(START,END)],dtype=np.int64)
            for j in np.flatnonzero(tau(k)):
                v=(v-int(tau(k)[j])*np.array([raw[top[j]][i] for i in range(START,END)],dtype=np.int64))%P
            return v
        allkeys=piv+NEW
        M=np.array([col(k) for k in allkeys],dtype=np.int64).T
        assert np.array_equal(M[:34,:34],G)
        L=M[34:,:34]@Q.T.inverse(G)%P
        assert L.tolist()==b['old_row_elimination']
        R=(M[34:,34:]-L@M[:34,34:])%P
        assert R[[0,2,3],:3].tolist()==q['known_natural_triple']
        assert R[1,:3].tolist()==q['q77_raw_triple']
        w=np.array(q['residual_functional'],dtype=np.int64)
        assert (w@M%P).tolist()==[0]*37+[24255]
        assert w@np.array([raw[NEW[-1]][j] for j in range(START,END)],dtype=np.int64)%P==43077
        assert J.determinant(M,P)*8949%P==27220
        assert J.determinant(R,P)*57032%P==27220
        d0=np.r_[np.zeros(34,dtype=np.int64),b['residual_after_old_witness']]
        assert w@d0%P==58748
        delta=Q.T.inverse(M)@d0%P
        assert np.array_equal(M@delta%P,d0) and delta[-1]==60842
        change=sum((int(c)*tau(k) for c,k in zip(delta,allkeys,strict=True)),
                   start=np.zeros(42,dtype=np.int64))%P
        c0=np.r_[np.asarray(ca['kernel_coefficients'],dtype=np.int64),np.zeros(4,dtype=np.int64)]
        b0=np.array(ca['btop'],dtype=np.int64)
        t=(b0-change)%P
        c1=(c0+delta)%P
        topo=lambda coeff:sum((int(c)*tau(k) for c,k in zip(coeff,allkeys,strict=True)),start=np.zeros(42,dtype=np.int64))
        assert np.array_equal((t+topo(c1))%P,(b0+topo(c0))%P)
        assert ((np.asarray(b['old_witness_values'])+(M@delta)[-4:])%P).tolist()==y[76:80].tolist()
        out.update(panel_passed_by_unit=True,projected_4by4=R.tolist(),actual_bottom_delta=d0.tolist(),
                   correction_delta=delta.tolist(),raw_top_delta=(-change%P).tolist(),target_last_four=y[76:80].tolist(),
                   modular_substitution_verified=True,
                   carried_basis=dict(unit=27220,kernel_pivots=allkeys,corrected_kernel_square=M.tolist(),
                                      kernel_coefficients=c1.tolist(),btop=t.tolist(),raw_cache=encode()))
    except ERRORS as ex:
        out['blocker']=dict(stage=stage,detail=repr(ex))
    save()


if __name__=='__main__':
    main()
