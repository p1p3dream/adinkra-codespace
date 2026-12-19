#!/usr/bin/env python3
"""Finish only the saved degree-two count-nine physical read of site 27."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import resource
from time import monotonic

from p05_full32_cartan_cumulative_85_117_133_constant_site27_finish import (
    A,C,CARRY,AUDIT,E,H,INHERITED,BASE_RANK,J,K,L,M,ORDERED,P,S,SITE,W,
    cl,decode,dot,gzwrite,load,rank,
)

NATIVE_STEM='p05_full32_cartan_cumulative_85_117_133_constant_site27_finish'
NATIVE='bfaf15a1e30af9e339cb3d3947118f1756c94cfedbd3d375343672c36b560424'
NATIVE_AUDIT='c802d073cfe00451fc2b71576ce80a43f6799ae40e8bf565e95b745a42b1af76'
STENCIL='8d9dbe332b5c02e2c433885c1a9d5fd03b0e4fdb82a7b6a30e2b486e076df5f6'
PARTIAL='8e9b29e35b12079e5a3a0329c4ae6734ffea8ac074eb65fc3650adea2584b1e6'
LABEL='(9, 2):direct'
CURSOR=4493
FIRST=[[2,228,[0,2,3,4,5,11,12,14,15]],'-108']
WIDTH=113
DONE={f'{n}:{k}' for n in (3,5,7,(9,1)) for k in ('direct','section')}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    old=E.hash_check(NATIVE_STEM+'-20261204.json',NATIVE)
    au=E.hash_check(NATIVE_STEM+'_audit-20261204.json',NATIVE_AUDIT)
    assert au['receipt']==NATIVE and not old['site_complete'] and not au['site_complete']
    assert old['carry_receipt']==CARRY and old['carry_audit']==AUDIT
    assert (old['stencils']['sha256'],old['reusable_partial_work']['sha256'])==(STENCIL,PARTIAL)
    st=load(old['stencils'])
    state=load(old['reusable_partial_work'])
    assert all(st[k]==state[k] for k in ('parts','complete','pullbacks','outer','site','index'))
    assert st['index']==SITE and len(st['complete']['pairs']['-2'])==8
    assert len(st['complete']['combined']['3'])==4754
    assert set(state['physical'])==DONE==set(au['completed_physical_reads'])
    assert not st['physical'] and not st['physical_progress']
    assert set(state['physical_progress'])=={LABEL}
    active=state['physical_progress'][LABEL]
    assert active['entries']==st['pullbacks'][LABEL] and active['entries'][CURSOR]==FIRST
    assert (len(active['entries']),active['cursor'],len(active['partial']))==(13950,CURSOR,WIDTH)
    assert sum(bool(F(c)) for c in active['partial'])==111
    assert (len(st['pullbacks']['(9, 1):section']),len(st['pullbacks']['(9, 2):direct']),
            len(st['pullbacks']['(9, 2):section']))==(4966,13950,0)
    ids=list(map(tuple,old['column_ids']))
    assert len(set(ids))==125 and ids[-2:]==[('pole',0),('pole',1)]
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_133_constant_site26_finish-20261204.json',CARRY)
    assert old['rows']==carry['rows'] and old['linear_comparison']==carry['linear_comparison']
    assert carry['column_ids']==old['column_ids']
    prior=carry['linear_comparison']
    assert prior['rank']==prior['augmented_rank']==BASE_RANK and len(old['rows'])==BASE_RANK
    def dense(v):
        y=decode(v)
        assert y.keys()<=set(ids)
        return [y.get(k,F(0)) for k in ids]
    x0=list(map(F,prior['particular']))
    Z=[dense(v) for v in prior['homogeneous_kernel_sparse']]
    assert len(Z)==INHERITED
    panel=[dense(r['nonzero_left'])+[F(r['target'])] for r in old['rows']]
    mt=A.LiveMeter()
    doc={k:v for k,v in old.items() if k not in
         {'measured_blocker','reusable_partial_work','metered_total','cost_by_stage','elapsed','peak_rss'}}
    doc.update(schema='p05-cumulative-85-117-133-constant-site27-contract-v1',
        native_receipt=NATIVE,native_audit=NATIVE_AUDIT,previous_partial=old['reusable_partial_work'],
        resume=dict(label=LABEL,index=CURSOR,first_unread=FIRST,width=WIDTH,nonzero_partial=111,
                    unread_in_read=9457,reused_complete_reads=sorted(DONE)),
        no_completed_physical_replay=True,no_signed_transpose_rebuild=True)
    def checkpoint():
        K.commit(a.out,doc|dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                    elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    try:
        mt.part='bind_only_count9_fixed_and_ordered_banks'
        ordered=E.hash_check('p05_full32_cartan_cumulative_85_117_final3-20261204.json',ORDERED)['ordered_count9_banks']
        assert ordered==old['actual_source_binding']['count9']
        transforms={}
        for r in (1,2):
            fm,om=ordered[str(r)]
            o=load(om)
            assert o['column_ids']==[[9,r,j] for j in range(17)] and o['fixed_bank_receipt']==fm['sha256']
            T=[list(map(F,v)) for v in o['columns']]
            if r==1:
                assert o['normalization']=='G(w)'
                assert len(state['physical']['(9, 1):direct'])==len(state['physical']['(9, 1):section'])==119
                assert len(T)==17 and all(len(v)==119 for v in T)
            else:
                assert len(T)==17 and all(len(v)==WIDTH for v in T)
                fix=load(fm)['columns']
                cols=[{(r0,u,tuple(m)):F(x) for (r0,u,m),x in col} for col in fix]
                assert len(cols)==WIDTH
                for j,b in enumerate(cols):
                    mt.stage=('index count9 bank',r,j)
                    mt.inc(len(b))
                    assert all(r0==r and r0+16-len(m)==9 for r0,u,m in b)
            transforms[r]=T
        def read_degree_two():
            rec=state['physical_progress'][LABEL]
            assert rec['entries']==st['pullbacks'][LABEL] and rec['cursor']==CURSOR
            acc=list(map(F,rec['partial']))
            rec['partial']=acc
            assert len(acc)==len(cols)
            entries=rec['entries']
            for j in range(CURSOR,len(entries)):
                (rr,u,word),x=entries[j]
                m=tuple(word)
                assert rr==2
                mt.stage=('literal physical contraction',SITE,LABEL,j,(rr,u,m))
                mt.inc(WIDTH)
                x=F(x)
                for i,col in enumerate(cols):
                    y=col.get((rr,u,m),0)
                    if y:
                        acc[i]+=x*y
                rec['cursor']=j+1
            state['physical_progress'].pop(LABEL)
            state['physical'][LABEL]=list(map(str,acc))
            assert not st['pullbacks']['(9, 2):section']
            state['physical']['(9, 2):section']=['0']*len(cols)
            return acc
        mt.part='remaining_literal_count9_reads'
        def reuse(n):
            return [F(x)-F(y) for x,y in zip(state['physical'][f'{n}:direct'],state['physical'][f'{n}:section'])]
        x3=reuse(3)
        heads={('pole',j):-x3[j] for j in (0,1)}
        for n in (5,7):
            heads.update(zip(sorted(k for k in ids if k[0]==n),reuse(n),strict=True))
        first=[F(x)-F(y) for x,y in zip(state['physical']['(9, 1):direct'],
                                       state['physical']['(9, 1):section'],strict=True)]
        heads.update({(9,1,j):dot(t,first) for j,t in enumerate(transforms[1])})
        second=read_degree_two()
        heads.update({(9,2,j):dot(t,second) for j,t in enumerate(transforms[2])})
        assert set(heads)==set(ids) and not state['physical_progress']
        target=x3[2]
        row=[heads[k] for k in ids]+[target]
        new=[dot(z,row[:-1]) for z in Z]
        residual=target-dot(x0,row[:-1])
        doc['inherited_restriction']=dict(read=list(map(str,new)),target_minus_particular=str(residual),
                                          coefficient_rank=int(any(new)),augmented_rank=int(bool(any(new) or residual)))
        panel.append(row)
        fit=K.kernel_ids(panel,ids)
        k0,k1=rank([r[:-1] for r in panel]),rank(panel)
        assert (k0,k1)==(fit['rank'],fit['augmented_rank'])==(BASE_RANK+int(any(new)),BASE_RANK+int(bool(any(new) or residual)))
        if k0<k1:
            left={j:{i:v[j] for i,v in enumerate(panel) if v[j]} for j in range(125)}
            _,ker=cl.exact_kernel(left,len(panel))
            z=next(v for v in ker if dot(v,[r[-1] for r in panel]))
            assert all(not dot(z,[r[j] for r in panel]) for j in range(125))
            doc.update(gate_decided=True,separator=dict(weights=list(map(str,z)),
                target=str(dot(z,[r[-1] for r in panel])),all_125_columns_checked=True))
        else:
            x=list(map(F,fit['particular']))
            ker=[dense(v) for v in fit['homogeneous_kernel_sparse']]
            assert all(dot(x,t[:-1])==t[-1] for t in panel)
            assert len(ker)==rank(ker)==125-k0 and all(not dot(k,t[:-1]) for k in ker for t in panel)
        doc['rows']=old['rows']+[dict(chart_row_index=SITE,target_coordinate=st['site'],order=0,
            nonzero_left=[(k,str(x)) for k,x in heads.items() if x],target=str(target),
            component_vectors=state['physical'])]
        doc.update(site_complete=True,linear_comparison=fit,no_positive_order_test=True,full_membership=False)
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        for rec in state['physical_progress'].values():
            rec['partial']=list(map(str,rec['partial']))
        doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
