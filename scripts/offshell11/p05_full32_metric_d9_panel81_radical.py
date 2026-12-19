#!/usr/bin/env python3
"""The two genuine radical-mode 21111 copies on the verified 81 row carry."""
from argparse import ArgumentParser
from math import prod
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_three_rows import A,B,N,P,Q,J,AUD,SCREEN,AUD81,CAR81,TARGET,ERRORS,Dual,A3,compress,inputs,left_transpose

PRE='dc16e9870a43cdcc6f3c7ed9d828533867914b63b4e83d0a460faac0a63434cf'
IDS=[('scalar','21111',0,j,'radical') for j in range(2)]
CONTROL=('scalar','22000',0,0,'radical')


def load():
    d=Q.DOC
    def p(s):return d/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    a=p('panel81_three_rows'); c=p('panel80_direct_completion').with_name(p('panel80_direct_completion').stem+'-carry81.json')
    b=p('panel80_missing_recovery');s=p('panel80_candidate_screen')
    assert tuple(map(N.W.digest,(a,c,b,s)))==(PRE,CAR81,AUD,SCREEN)
    ar,ca,br,sr=map(A.load,(a,c,b,s))
    assert (N.W.digest(lg(a)),N.W.digest(lg(s)))==(ar['ledger'],sr['ledger'])
    prev=A.load(lg(a)); old=A.load(lg(s))
    assert ar['finished']==24 and ar['gain_rank']==0
    G=np.array(ca['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    assert J.determinant(G,P)*8949%P==16507
    W=A3@np.column_stack((-np.array(br['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    rho=A3@np.array(br['natural_rows_80_to_83_residual'],dtype=np.int64)%P
    assert rho.tolist()==prev['residual']==[49903,53691,42927]
    raw={tuple(k):v[:] for k,v in ca['carried_basis']['raw_cache']}
    for t in prev['measured_cells']:
        k=tuple(t['id']);a=raw.setdefault(k,[None]*42)
        assert a[t['row']-42] is None
        a[t['row']-42]=t['value']
    piv=list(map(tuple,ca['carried_basis']['kernel_pivots']))
    ids,ip,TC,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    def cvec(k):
        a=np.array(raw[k],dtype=np.int64)
        if len(k)<5:
            for i in np.flatnonzero(TC[:,ix[k]]):a=(a-int(TC[i,ix[k]])*np.array(raw[tops[i]],dtype=np.int64))%P
        return a
    K=np.array([cvec(k) for k in piv],dtype=np.int64).T
    assert not (W@K%P).any() and np.array_equal(K[:39],G)
    ctl=next(t for t in old['attempts'] if tuple(t['id'])==CONTROL)
    assert ctl['natural']==[0]*4
    assert ctl['raw_values']==raw[CONTROL] and len(ctl['id'])==5 and not (W@np.array(raw[CONTROL])%P).any()
    return prev,old,ca,W,rho,raw,piv,G,K,ctl


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    prev,old,ca,W,rho,raw,piv,G,K,ctl=load()
    assert all(k not in raw for k in IDS)
    words,y=inputs()
    wl=[words[i] for i in range(42,84)]
    out=dict(schema='p05-d9-panel81-radical-v1',parent=PRE,carry=CAR81,prime=P,old_unit=16507,
             residual=rho.tolist(),ids=IDS,mode='radical',prior_active_not_replayed=True,
             archived_radical_control=dict(id=CONTROL,natural=(W@np.array(raw[CONTROL])%P).tolist(),physical_replay=False),
             cap=Q.CAP,natural_proxy=7118548,folded_proxy=15390144,literal_reads=[],results=[])
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=x.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');q.replace(x.out)
    save()
    phase='radical packet binding'
    try:
        r=Dual(wl,W,lambda _:None,check_left=False).reader
        f,lo,hi,n=r.high('scalar','21111')
        assert len(lo)==1 and len(hi)==2
        pp=Q.packets(f,False,wl)
        H=(2,1,1,1,1)
        stat,s=compress(pp,H,emit=True,nrows=42,work_cap=Q.CAP)
        prep=sum(stat['arithmetic_work'])
        pk=[(0,w,w,dict(q),{},()) for w,q,_ in s]
        plan=Q.FactoredPlan(f,H,{u[2] for u in pk})
        out.update(normalization=n,packet_sha256=stat['compressed_packet_digest'],
                   prepared_packets=len(s),prep=prep,right=[])
        save()
        for j,k in enumerate(IDS):
            phase=('right native radical',j)
            rv=hi[j]
            norm=0
            # Literal signed Weyl partner in the four spinor slots.
            for a,c in rv.items():
                ps=[f.geo['weyl_spin'][i] for i in a]
                t=(*sorted(i for i,d in ps[:3]),ps[-1][0])
                kk,cc=f.F.Rdual(t)
                norm+=c*prod(d for _,d in ps)*cc*rv.get(kk,0)
            norm%=P
            r0,rr=Q.scalar_right(f,plan,rv,pk,Q.CAP-prep)
            assert norm==3042 and norm*rr['norm_inverse']%P==1
            used=prep+rr['moves']
            out['right'].append(dict(id=k,literal_norm=norm,proof=rr,base_moves=used));save()
            vals=[]
            for i in range(42):
                phase=('literal radical left',j,42+i)
                pk0=[(0,w,w,{},dict(e[i]),()) for w,q,e in s]
                rx={j:{p:v for p,v in d.items() if pk0[p][4]} for j,d in r0.items()}
                y0,ll=left_transpose(f,plan,lo,pk0,{a:t for a,t in rx.items() if t},Q.CAP-used)
                if 'new_radical_literal_control' not in out and i>=39:
                    # Independently use the forward exterior evaluator on a
                    # literal fresh row, with only radical packets in its bank.
                    yy,ss=B.C.compact_columns(f,plan,lo[0],pk0,[{a:t for a,t in rx.items() if t}],1,
                                                Q.CAP-used-ll['moves'])
                    assert yy==[y0] and used+ll['moves']+ss['moves']+ss['dot_terms']<=Q.CAP
                    out['new_radical_literal_control']=dict(id=k,row=42+i,value=y0[0],forward=ss,transpose=ll)
                assert used+ll['moves']<=Q.CAP
                vals.append(y0[0]);out['literal_reads'].append(dict(id=k,row=42+i,value=y0[0],charged=used+ll['moves']))
                save()
            ry=W@np.array(vals,dtype=np.int64)%P
            out['results'].append(dict(id=k,raw=vals,natural=ry.tolist()));save()
        g=np.array([x['natural'] for x in out['results']],dtype=np.int64).T
        out['natural_rank']=Q.B.minor(g)['rank']
        out['augmented_rank']=Q.B.minor(np.column_stack((g,rho)))['rank']
        out['both_new_radical_zero']=not g.any()
    except ERRORS as e:
        out['blocker']=dict(stage=phase,detail=repr(e))
    save()


if __name__=='__main__':
    main()
