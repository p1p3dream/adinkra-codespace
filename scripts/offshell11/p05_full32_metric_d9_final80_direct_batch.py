#!/usr/bin/env python3
"""Read the final axis on a bounded batch of direct normalized primitives."""
from argparse import ArgumentParser
from math import prod
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_final80_coverage_dual import (
    A,B,N,P,Q,T,ERRORS,Dual,inputs,fixed_q77,fold,compress,graph)
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

PRE='6e613e6140b1c0f3239d934087a230ef4a255c005a1081c6dc9256c51cc2076d'
COVER='5ab445bf1c705475155437c675f546f48862afc04f9e81c92ecda9103a858ab6'
CONTROL=('scalar','22000',0)
TEST=[('scalar','21111',0),('scalar','21111',1)]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume-control',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    base=Q.DOC/'p05_full32_metric_d9_genuine_final80_full31100-20261203'
    parent=base.with_suffix('.json')
    inventory=base.with_name(base.name+'-inventory.json')
    assert N.W.digest(parent)==PRE
    a=A.load(parent)
    assert N.W.digest(inventory)==a['inventory']
    iv=A.load(inventory)
    d=Q.DOC/'p05_full32_metric_d9_genuine_final80_coverage_dual-20261203'
    assert N.W.digest(d.with_suffix('.json'))==COVER
    c=A.load(d.with_suffix('.json'))
    cl=d.with_name(d.name+'-ledger.json')
    assert N.W.digest(cl)==c['ledger']
    cache={tuple(j['id']):j['raw'] for j in A.load(cl)['complete_raw_top_joins']}
    aq,q=fixed_q77()
    unit=aq['retained_unit79']; target=aq['residual_mod_prime']
    assert unit==20923 and target==58748 and cache[CONTROL]==16170
    w=np.array(q['residual_functional'],dtype=np.int64)
    assert w.tolist()==aq['final_schur_vector']
    ids,ip,tau,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    def top(k):
        h=ix[k]
        return [(ids[ip[j]],int(tau[j,h]),cache[ids[ip[j]]]) for j in np.flatnonzero(tau[:,h])]
    def correction(k):return sum(a*b for _,a,b in top(k))%P
    assert [correction(k) for k in [CONTROL]+TEST]==[16170,18822,46699]
    assert all(len(top(k))==6 for k in [CONTROL]+TEST)
    assert all(k not in cache for k in TEST)
    ts=[]
    for e in iv['unread_inventory']:
        if e['type']==T and e['mode']=='direct' and e['weight_supported']:
            missing={tuple(j['id']) for j in e['unread_with_archived_top_not_fully_joinable']}
            ts.extend(tuple(j) for j in e['unread_with_top_correction_archived'] if tuple(j) not in missing)
    assert len(ts)==14 and len(set(ts))==14
    assert all(k not in cache and all(j in cache for j,_,_ in top(k)) for k in ts)
    out=dict(schema='p05-d9-final80-direct-batch-v1',parent=PRE,prime=P,unit79=unit,target_residue=target,
             functional=w.tolist(),cap=Q.CAP,reads=[],preflights=[],eligible_direct_traceless_ids=ts,
             no_top_source_replay=True,no_full_block_replay=True)
    used=0
    resumed=False
    if x.resume_control:
        cp=A.load(x.resume_control)
        assert cp['parent']==PRE and cp['functional']==w.tolist()
        assert cp['control_passed'] and len(cp['reads'])==1
        assert cp['reads'][0]['id']==list(CONTROL) and cp['reads'][0]['raw']==16170
        assert cp['reads'][0]['corrected']==0
        out['reads']=cp['reads']
        out['control_passed']=True
        out['resumed_control_checkpoint']=N.W.digest(x.resume_control)
        out['prior_failed_attempt']=cp['blocker']
        out['prior_charged_moves']=used=cp['moves']
        resumed=True
    phase='initial'
    def save():
        out.update(moves=used,seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(x.out)
    def charge(n):
        nonlocal used
        if used+n>Q.CAP:
            raise RuntimeError(('shared batch move cap',used,n,Q.CAP))
        used+=n
    def put(k,y,n,pr,li,rj):
        b=correction(k)
        s=(int(y)-b)%P
        z=dict(id=k,raw=int(y),top_subtraction=b,top_terms=top(k),corrected=s,
               normalization=n,raw_basis_indices=[li,rj],proof=pr)
        out['reads'].append(z)
        if k==CONTROL:
            assert int(y)==16170 and not s
            out['control_passed']=True
        elif s:
            co=target*pow(s,-1,P)%P
            assert co*s%P==target
            out.update(pivot=z,unit80=unit*s%P,coefficient=co,natural_append_sign=1)
        save()
        return s
    save()
    try:
        ww,_=inputs()
        words=[ww[j] for j in range(42,80)]
        R=Dual(words,w[None,:],lambda _:None,check_left=False)
        frames={}
        # Each distinct normalized direct block has one packet compression and
        # one graph; all left copies at a right index share its normalized RHS.
        def prep(typ,lab):
            name=typ,lab
            if name in frames:return frames[name]
            f,lo,hi,n=R.reader.high(*name)
            pp0,_=R.packet_data(typ,'direct',f)
            z,em=compress(pp0,tuple(map(int,lab)),emit=True,nrows=1,work_cap=Q.CAP-used)
            pay=sum(z['arithmetic_work'])
            charge(pay)
            pp=[(0,i,i,dict(q),dict(e[0]),()) for i,q,e in em]
            pl=Q.FactoredPlan(f,tuple(map(int,lab)),{a[2] for a in pp})
            band=graph(pl,pp)
            u=dict(type=typ,highest=lab,prep_moves=pay,descendant_nodes=len(band[1]),
                   polynomial_packet_digest=z['compressed_packet_digest'],compressed_packets=len(pp),
                   weighted_exterior=z['multiplicity_weighted_entries_after'][0])
            out['preflights'].append(u)
            frames[name]=f,lo,hi,n,pp,pl,u
            save()
            return frames[name]
        def execute(typ,lab,rj,left_keys):
            nonlocal phase
            f,lo,hi,n,pp,pl,_=prep(typ,lab)
            R.reader.high(typ,lab) # restores the matching signed Weyl operation
            assert all(0<=i<len(lo) for i,_ in left_keys) and rj<len(hi)
            phase=('right',typ,lab,rj)
            if typ=='scalar':
                h,s=Q.scalar_right(f,pl,hi[rj],pp,Q.CAP-used)
            else:
                assert typ==T and lab[0]=='2'
                h,s=B.S.full_right(f,pl,hi[rj],pp,Q.CAP-used)
                assert s['norm_inverse']==pow(n['copy_normalization']['unit_pivots'][rj],-1,P)
            charge(s['moves'])
            phase=('left',typ,lab,rj)
            val,b=left_transpose(f,pl,[lo[i] for i,_ in left_keys],pp,h,Q.CAP-used)
            charge(b['moves'])
            stage=dict(right=s,left=b,moves=used,shared_left_indices=[i for i,_ in left_keys])
            if typ=='scalar':
                right=hi[rj]
                norm=0
                for k,c0 in right.items():
                    g=[f.geo['weyl_spin'][i] for i in k]
                    hk=(*sorted(j for j,_ in g[:3]),g[3][0])
                    z0,cz=f.F.Rdual(hk)
                    norm+=c0*prod(a0 for _,a0 in g)*cz*right.get(z0,0)
                norm%=P
                assert norm and norm*s['norm_inverse']%P==1
                stage['native_norm_check']=norm
            for j,((li,k),v) in enumerate(zip(left_keys,val,strict=True)):
                if put(k,v,n,stage,li,rj) and k!=CONTROL:
                    out['unreported_already_contracted_ids']=[t for _,t in left_keys[j+1:]]
                    save()
                    return True
            return False
        if not resumed:
            phase='literal scalar control'
            _,lo,hi,_,_,_,z=prep(*CONTROL[:2])
            assert len(lo)==len(hi)==1 and [z[k] for k in ('prep_moves','weighted_exterior','compressed_packets','descendant_nodes')]==[3288,2030,2,2]
            assert not execute(*CONTROL[:2],0,[(0,CONTROL)]) and out['control_passed']
        phase='direct scalar 21111'
        _,lo,hi,_,_,_,z=prep(*TEST[0][:2])
        assert len(lo)==1 and len(hi)==2 and [z[k] for k in ('prep_moves','weighted_exterior','compressed_packets','descendant_nodes')]==[5714,5474,4,6]
        for rj,k in enumerate(TEST):
            if execute(*k[:2],rj,[(0,k)]):
                return

        groups={}
        for key in ts:
            groups.setdefault((key[1],key[3]),[]).append((key[2],key))
        costs={}
        for lab in sorted({k[0] for k in groups}):
            phase=('direct tensor preflight',lab)
            u=prep(T,lab)[-1]
            costs[lab]=u['weighted_exterior']
        order=sorted(groups,key=lambda h:(costs[h[0]]/len(groups[h]),costs[h[0]],h))
        out['planned_group_order']=[dict(highest=h[0],right=h[1],ids=[k for _,k in groups[h]],
                                         weighted_exterior=costs[h[0]]) for h in order]
        save()
        for lab,rj in order:
            if execute(T,lab,rj,sorted(groups[lab,rj])):
                return
        out['completed_bounded_batch_modular_zero_only']=True
    except ERRORS as e:
        out['blocker']=dict(phase=phase,detail=repr(e))
    save()


if __name__=='__main__':
    main()
