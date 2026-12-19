#!/usr/bin/env python3
"""Checkpoint the four genuine Weyl adjoints and pair them with the sealed kernel."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_constraint_family import (
    A,DOC,P,Q,J,N,L,H,RAW101,TWO,context,sha,weyl,WeylFrame,TwoFrame,ERRORS,
    right_rows,packets_for,read_highs,INVENTORY,verify_paired_literal,
    B,Budget,fold,compress,graph,build_masks,fused,literal_check,make_seeds,right_reverse,measure,
    push,
)

KERNEL='108c17f9ae6f7c8f0d30c91ec6d54bcb9fa89655716a63a7db0fd03d3f18ad1f'
HSHA='a614350bee63382c2123ad8473c933f63cf4c3b3c84bf32c36ddcffe69654ecc'
HISTORY='71a1cc2b7e15a1d1335499f88b9751ba2e2975848c667f296f07acd434c06ff9'


def load_kernel(path,static,frame):
    assert sha(path)==KERNEL and sha(static)==HSHA
    old=json.loads(gzip.decompress(static.read_bytes()))
    keys,hr=right_rows(frame)
    assert old['constraint_family']=='direct Weyl 32111'
    assert old['keys']==[list(k) for k in keys]
    assert old['H']==[[list(u) for u in sorted(row.items())] for row in hr]
    assert (len(hr),len(keys),sum(map(len,hr)))==(17755,7758,53943)
    d=A.load(path)
    assert d['prime']==P and d['source_sha256']==HSHA and d['rank']==7734
    assert len(d['pivot_input_rows'])==len(set(d['pivot_input_rows']))==7734
    assert len(d['pivot_columns'])==len(set(d['pivot_columns']))==7734
    assert sorted(set(range(7758))-set(d['pivot_columns']))==d['free'] and len(d['free'])==24
    K=np.zeros((7758,24),dtype=np.int64)
    for j,v in enumerate(d['kernel']):
        for i,c in v:
            assert 0<i+1<=len(keys) and 0<c<P and not K[i,j]
            K[i,j]=c
    assert np.array_equal(K[d['free']],np.eye(24,dtype=np.int64))
    for row in hr:
        assert not (np.asarray(list(row.values()),dtype=np.int64)@K[list(row)]%P).any()
    cert=dict(raw_constraints=[len(hr),len(keys)],nnz=sum(map(len,hr)),right_rank=d['rank'],
              kernel_dimension=24,free_columns=d['free'],all_raw_rows_checked=True,
              identical_key_order=True,kernel_file=KERNEL,static_constraints=HSHA)
    return keys,K,cert


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('kernel',type=Path)
    cli.add_argument('out',type=Path)
    x=cli.parse_args()
    assert not x.out.exists()
    start=monotonic()
    st=DOC/'p05_full32_metric_d9_genuine_final_constraint_family_static_H-20261204.json.gz'
    hst=DOC/'p05_full32_metric_d9_genuine_final_constraint_family-20261204.json'
    assert sha(hst)==HISTORY
    past=A.load(hst)
    assert past['selected']['family']=='weyl_direct' and past['blocker']['stage']=='sparse row-space certificate'
    raw101=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(raw101)==RAW101 and A.load(raw101)['determinant_101']==4160
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,_,rows,wr,_,_,_,R,_,U,_,_,W,C,r=context(carry,100)
    lw=L@W%P;lc=L@C%P
    tgt=(L@r%P).tolist()
    assert tgt==[51509,25820] and np.array_equal(C@U%P,W@R%P)
    data=dict(schema='p05-d9-direct-weyl32111-sealed-kernel-pairing-v1',prior_attempt=HISTORY,
              retained_raw_101=RAW101,left_blocks=[],target=tgt,prime=P,rows=rows,cap=Q.CAP,
              preserved_selected_crosses=400,no_row_history_elimination=True,mode='direct_weyl_only')
    def save():
        data.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        p=x.out.with_suffix('.tmp')
        p.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
        p.replace(x.out)
    save()
    stage='independent static-kernel audit'
    try:
        f=WeylFrame()
        keys,K,cert=load_kernel(x.kernel,st,f)
        idx={k:i for i,k in enumerate(keys)}
        char=next(d for d in A.load(INVENTORY)['inventory'] if tuple(d['highest_weight'])==H)
        assert char['left_multiplicity']==2 and char['right_multiplicity']==24
        cert.update(character_ref=sha(INVENTORY),character=char,
                    lift_by_unit_pivot_chart_and_exact_character=True)
        data['kernel_audit']=cert
        stage='two literal left-highest seeds'
        ref=DOC/'p05_full32_metric_b8_two_form_promote-20261203.json'
        assert sha(ref)==TWO
        z=next(a for a in A.load(ref)['blocks'] if a['weight']=='32111')
        proof={j:z['highest'][k] for j,k in [('E','left'),('R','right')]}
        src=next(s.parent for s in Path('/tmp').glob('p05*/32111/R-highest.in')
                 if sha(s)==proof['R']['input_sha256'] and sha(s.with_suffix('.out'))==proof['R']['output_sha256'])
        ft=TwoFrame()
        le,_=read_highs(src,H,ft,proof)
        assert len(le)==2 and ft.F.up==f.F.up and ft.F.down==f.F.down
        for v in le:
            for root in f.F.up:
                hold={}
                for k,c in v.items():
                    for b,w in Q.B.B.ext_act(k,root).items():push(hold,b,c*w)
                assert not hold
        data['left_binding']=dict(reference=TWO,proof=proof['E'],same_literal_weyl_exterior_action=True)
        stage='direct Weyl packet intersection'
        wl=[words[j] for j in wr]
        chart=DOC/'p05_full32_metric_top_chart-20261203.json'
        lo,up=packets_for((f,'direct'),wl,chart)
        folds=sum((fold(lo,lw[i],i)+fold(up,-lc[i]%P,i) for i in range(2)),[])
        z,src=compress(folds,H,emit=True,nrows=2,work_cap=Q.CAP)
        pkt=[];axis=[]
        for w,y,ex in src:
            for i,v in enumerate(ex):
                if v:
                    pkt.append((0,w,w,dict(y),dict(v),()))
                    axis.append(i)
        assert [axis.count(i) for i in range(2)]==[19,19]
        old=next(s for s in past['prices'] if s['family']=='weyl_direct')
        assert z['compressed_packet_digest']==old['compressed_packet_sha256']
        plan=Q.FactoredPlan(f,H,{r[2] for r in pkt})
        assert plan.work==old['selected_gram_plan_moves']==306017
        data['prepared']=dict(selected_gram=plan.work,packet_counts=[19,19],packet_digest=z['compressed_packet_digest'])
        gr=graph(plan,pkt)
        cc=Budget(sum(z['arithmetic_work']))
        m,mask,ps=build_masks(f,plan,pkt,gr,cc,{})
        assert ps==old['left_price']['mask']
        data['prepared']['mask']=ps
        save()
        B.S.weyl=weyl
        for ell,seed in enumerate(le):
            stage=f'left copy {ell} shared masked descent'
            left=dict(left_copy=ell,axes=[])
            data['left_blocks'].append(left)
            dt,nd=fused(f,plan,pkt,seed,gr,m,mask,cc,{})
            left['signed_branch']=literal_check(f,plan,pkt,seed,gr[0],dt,nd,cc)
            assert left['signed_branch']['compared_nonzero']
            seeds=[]
            for i in range(2):
                indices=[j for j,v in enumerate(axis) if v==i]
                ind={j:k for k,j in enumerate(indices)}
                p2=[pkt[j] for j in indices]
                d0={(j,ind[k]):v for (j,k),v in dt.items() if k in ind}
                g=graph(plan,p2)
                s,info=make_seeds(f,plan,g[0],d0,p2,Q.CAP-cc.used)
                cc.meter('seed_assembly',info['moves'])
                seeds.append(s)
            for i in range(2):
                stage=f'left copy {ell}, functional {i+1} raw adjoint'
                cov,steps=right_reverse(f,plan,seeds[i],cc)
                assert set(cov)<=set(idx)
                old_trace=past['selected']['left_results'][ell]['axes'][i]
                assert steps==old_trace['right'] and cc.used==old_trace['physical_charge']
                raw=sorted((idx[k],z) for k,z in cov.items())
                a=dict(functional=i+1,raw_covector=raw,charged_moves=cc.used,transpose=steps)
                left['axes'].append(a)
                save() # Persist the raw adjoint before pairing.
                a['restriction']=([v for _,v in raw]@K[[j for j,_ in raw]]%P).tolist()
                save()
            M=np.array([a['restriction'] for a in left['axes']],dtype=np.int64)
            left['quotient_rank']=Q.B.minor(M)['rank']
            left['augmented_rank']=Q.B.minor(np.column_stack((M,tgt)))['rank']
            save()
        M=np.column_stack([np.array([a['restriction'] for a in b['axes']],dtype=np.int64) for b in data['left_blocks']])
        k=Q.B.minor(M)
        data.update(combined_quotient_rank=k['rank'],combined_target_augmented_rank=Q.B.minor(np.column_stack((M,tgt)))['rank'],
                    physical_charge=cc.used,shared_plan_work_including_solves=plan.work,
                    both_left_blocks_complete=True)
        save()
        if k['rank']:
            stage='literal disjoint verification of quotient gains'
            bank=defaultdict(list)
            for j,*a in lo:bank[j+42].append((0,*a))
            for j,*a in up:bank[j].append((0,*a))
            data['witnesses']=[]
            for j in k['cols']:
                ell,t=divmod(j,24)
                seed=le[ell]
                v={a:int(c) for a,c in zip(keys,K[:,t],strict=True) if c}
                g=dict(left_copy=ell,kernel_column=t,free_slot=cert['free_columns'][t],
                       paired=M[:,j].tolist(),right_kernel_support=len(v),literal=[])
                data['witnesses'].append(g)
                save()
                D=[]
                for i in range(104):
                    pk0=bank[i]
                    q0,sp=compress(fold(pk0,[1],0),H,emit=True,nrows=1,work_cap=Q.CAP)
                    a=dict(row=i)
                    g['literal'].append(a)
                    if not sp:a['values']=[0]
                    else:
                        p3=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in sp]
                        pl=Q.FactoredPlan(f,H,{z[2] for z in p3})
                        gh=graph(pl,p3)
                        measure(f,pk0,[1],H,seed,[v],[1],[(ell,t)],a,save,
                                x.out.with_name(x.out.stem+f'-L{ell}-K{t}-row{i}-dots.json'),
                                prepared=(q0,p3,pl,gh),weyl_form=weyl)
                        if 'values' not in a:raise RuntimeError((i,a.get('blocker')))
                    D.append(a['values'][0])
                V=verify_paired_literal(L,W,C,np.asarray(D[42:]),np.asarray(D[:42]),M[:,j])
                g['verified_literal_four']=V.tolist()
                save()
    except ERRORS as e:
        data['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
