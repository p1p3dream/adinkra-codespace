#!/usr/bin/env python3
"""Check the resumed order-zero site-58 native stencil ledger and exact affine result."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from p05_full32_cartan_cumulative_85_117_133_constant_site58_finish import (
    AUDIT,CARRY,CUBIC,MODES,PAIRS,SITE,VALS,BASE_RANK,CARRY_STEM,INHERITED,
    NATIVE_STEM,NATIVE,NATIVE_AUDIT,PARTIAL,LABEL,CURSOR,LOW_SOURCE,E,H,J,K,V,decode,dot,load,rank,
)


def combine(terms):
    out={}
    for s,v in terms:
        for k,x in v.items():
            a=out.get(k,F(0))+s*x
            if a:
                out[k]=a
            else:
                out.pop(k,None)
    return out


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('receipt',type=Path)
    parser.add_argument('out',type=Path)
    a=parser.parse_args()
    assert not a.out.exists()
    raw=a.receipt.read_bytes()
    z=json.loads(raw)
    assert (z['carry_receipt'],z['carry_audit'],z['pair_chart_receipt'],z['site_index'])==(CARRY,AUDIT,PAIRS,SITE)
    old_panel=E.hash_check(CARRY_STEM+'-20261204.json',CARRY)
    old_audit=E.hash_check(CARRY_STEM+'_audit-20261204.json',AUDIT)
    assert old_audit['receipt']==CARRY and old_audit['homogeneous_directions']==INHERITED
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    anchors=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',PAIRS)
    prev=E.hash_check(NATIVE_STEM+'-20261204.json',NATIVE)
    prev_audit=E.hash_check(NATIVE_STEM+'_audit-20261204.json',NATIVE_AUDIT)
    assert (z['native_receipt'],z['native_audit'],prev_audit['receipt'])==(NATIVE,NATIVE_AUDIT,NATIVE)
    assert z['previous_partial']==prev['reusable_partial_work'] and z['previous_partial']['sha256']==PARTIAL
    native=load(z['previous_partial'])
    rr=native['parts'][LABEL]
    assert rr['cursor']==CURSOR==prev_audit['cursor'] and rr['entries'][CURSOR]==[[2,118,28147],'8']
    assert len(rr['accumulator'])==14014 and len(rr['entries'])-CURSOR==1118
    assert z['no_completed_factor_replay'] and z['no_negative_or_pilot_replay']
    assert z['resume']['ordered_suffix']==prev_audit['later_factors']
    ids=list(map(tuple,z['column_ids']))
    assert list(map(list,ids))==old_panel['column_ids']==base['column_ids'] and len(set(ids))==125
    assert ids[-2:]==[('pole',0),('pole',1)]
    assert old_panel['rows']==z['rows'][:BASE_RANK] and z['inherited_directions']==INHERITED
    assert z['target_coordinate']==base['rows'][SITE]['target_coordinate']
    assert z['secondary_pair_receipt']==LOW_SOURCE
    secondary=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed_resume-20261204.json',LOW_SOURCE)
    assert z['archived_pairs']==[secondary['complete_artifacts'][str(SITE)],anchors['priced_sites'][str(SITE)]['artifact']]
    low,high=[load(m) for m in z['archived_pairs']]
    assert low['target']==high['target']==z['target_coordinate']
    assert low['valuation2_receipt']==z['archived_pairs'][1]['sha256']
    assert [len(low['input_valuation0']),len(low['input_valuation1']),len(high['input_valuation2'])]==z['archived_pair_support']==[1455,2693,1590]
    assert z['complete_sites_excluded']==sorted(r['chart_row_index'] for r in old_panel['rows'] if not r['order'])==[6,7,26,27,28,29,30,31,32,33,34,35,36,39,42,44,45,46,47,48,49,54,55,56,57,59,61,62,63,64,65,77]
    screen={i:v['valuation2_stencil_nnz'] for i,v in anchors['priced_sites'].items() if int(i) not in z['complete_sites_excluded']}
    assert screen==z['valuation2_support_screen'] and len(screen)==27
    assert min(screen,key=lambda i:(screen[i],int(i)))==str(SITE)
    assert z['no_repricing'] and 'literal_selected_site_outer' not in z['cost_by_stage']
    assert z['measured_outer_support']==prev['measured_outer_support']
    assert z['cubic']=={str(v):list(map(list,cc)) for v,cc in CUBIC.items()}
    modes={v:{w for w in product((-1,0,1),repeat=3) if sum(w)==v} for v in VALS}
    for v,comb in CUBIC.items():
        assert modes[v]=={(a,b,c) for a,b,c in product(MODES,repeat=3) if (a+b,c) in comb}
    assert 0<z['metered_total']==sum(z['cost_by_stage'].values())<=15_000_000
    assert all(16+2*r-(n+2*sec+2*d)>=3 for n,r in {(3,0),(5,0),(7,0),(9,1)}
               for sec,d in product((0,1),repeat=2))
    doc=dict(schema='p05-three-root-constant-site58-finish-audit-v1',receipt=sha256(raw).hexdigest(),
        coordinate=z['target_coordinate'],site_index=SITE,all_125_ids=True,both_pole_tails=True,
        preserved_negative_rows=26,preserved_order_zero_rows=32,inherited_directions=INHERITED,ordered_Laurent_word_counts={v:len(w) for v,w in modes.items()},
        no_equations_inherited_from_smaller_pencils=True,metered_total=z['metered_total'],
        site_complete=z['site_complete'],
        resume_index=CURSOR,resume_label=LABEL,resume_entry=rr['entries'][CURSOR],
        reused_completed_parts=prev_audit['complete_factors'])
    def preserve(st):
        assert st['outer']==native['outer'] and st['complete']['pairs']==native['complete']['pairs']
        assert len(st['complete']['pairs']['-2'])==10
        doc.update(mode_minus_two_retained=True, mode_minus_two_empty=False)
        for k in prev_audit['complete_factors']:
            new,old=st['parts'][k],native['parts'][k]
            assert set(new)==set(old)
            assert all(new[f]==old[f] for f in old if f!='accumulator')
            assert decode(new['accumulator'])==decode(old['accumulator'])
        rn=st['parts'][LABEL]
        assert rn['entries']==rr['entries'] and CURSOR<=rn['cursor']<=len(rr['entries'])
        doc['resumed_factor_new_inputs']=rn['cursor']-CURSOR
    if z['site_complete']:
        assert len(z['rows'])==BASE_RANK+1 and not z['full_membership']
        result=z['rows'][-1]
        assert result['order']==0 and result['target_coordinate']==z['target_coordinate']
        st=load(z['stencils'])
        preserve(st)
        assert doc['resumed_factor_new_inputs']==1118
        assert st['site']==z['target_coordinate']
        P0=load(z['archived_pairs'][0])
        P2=load(z['archived_pairs'][1])
        pairs={int(s):decode(v) for s,v in st['complete']['pairs'].items()}
        assert pairs[0]==decode(P0['input_valuation0'])
        assert pairs[1]==decode(P0['input_valuation1'])
        assert pairs[2]==decode(P2['input_valuation2'])
        outer={int(v):decode(w) for v,w in st['outer'].items()}
        parts=st['parts']
        for s in (-2,-1):
            words=[(a,b) for a,b in product(MODES,repeat=2) if a+b==s]
            assert pairs[s]==combine((1,decode(parts[f'pair:{a},{b}']['accumulator'])) for a,b in words)
            for aa,bb in words:
                p0=parts[f'pair:{aa},{bb}']
                assert decode(p0['entries'])==outer[aa] and p0['cursor']==len(p0['entries'])
        combined={}
        for v,reads in CUBIC.items():
            ds=[]
            for s,c in reads:
                p0=parts[f'triple:{s};{c}']
                assert p0['count']==5+2*s and p0['mode']==c
                assert decode(p0['entries'])==pairs[s] and p0['cursor']==len(p0['entries'])
                ds.append((1,decode(p0['accumulator'])))
            cube=combine(ds)
            assert cube==decode(st['complete']['cubic'][str(v)])
            combined[5+2*v]=combine(((1,cube),(-80,pairs.get(v,{})),(1536,outer.get(v,{}))))
            assert combined[5+2*v]==decode(st['complete']['combined'][str(v)])
        folded={}
        for nn,v in combined.items():
            for (r,u,mm),q in v.items():
                t,sg=J.EV.signed_complement(mm)
                for nn0,k,x in ((nn,(r,u,mm),q),(r+16-t.bit_count(),(r,u,t),-sg*(-1)**u.bit_count()*q)):
                    w=folded.setdefault(nn0,{})
                    y=w.get(k,0)+x
                    if y:
                        w[k]=y
                    else:
                        w.pop(k,None)
        def pull(table,n,sec,rr0):
            k=n+2*sec
            d=combine(((1,V.pre_d(table.get(k,{}),0)),(1,V.pre_d(table.get(k+2,{}),1))))
            return {(r-2*sec,u,m):x for (r,u,m),x in d.items() if r>=2*sec and (rr0 is None or r-2*sec==rr0)}
        for n,rr0 in ((3,None),(5,None),(7,None),(9,1),(9,2)):
            tag=str(n if rr0 is None else (n,rr0))
            table=combined if rr0==1 else folded
            for sec,kind in enumerate(('direct','section')):
                key=tag+':'+kind
                q=pull(table,n,sec,rr0)
                saved=st['pullbacks'][key]
                t={(r,u,tuple(m)):F(x) for (r,u,m),x in saved}
                assert len(t)==len(saved) and q==t
                if not q:
                    assert not any(map(F,result['component_vectors'][key]))
        def physical(key):
            return [F(x)-F(y) for x,y in zip(result['component_vectors'][str(key)+':direct'],
                                              result['component_vectors'][str(key)+':section'])]
        xs=physical(3)
        assert xs[2]==F(result['target'])
        literal={k:v for n in (5,7) for k,v in zip(sorted(i for i in ids if i[0]==n),physical(n))}
        literal.update({('pole',j):-xs[j] for j in (0,1)})
        for rr in (1,2):
            key=(9,rr)
            fm,om=z['actual_source_binding']['count9'][str(rr)]
            ob=load(om)
            assert ob['fixed_bank_receipt']==fm['sha256'] and ob['column_ids']==[[9,rr,j] for j in range(17)]
            literal.update({(9,rr,j):dot(list(map(F,v)),physical(key)) for j,v in enumerate(ob['columns'])})
        assert set(literal)==set(ids)
        assert {k:v for k,v in literal.items() if v}==decode(result['nonzero_left'])
        def dense(v):
            y=decode(v)
            return [y.get(k,F(0)) for k in ids]
        matrix=[dense(r['nonzero_left'])+[F(r['target'])] for r in z['rows']]
        rr=matrix[-1]
        old=old_panel['linear_comparison']
        y=rr[-1]-dot(list(map(F,old['particular'])),rr[:-1])
        projected=[dot(dense(w),rr[:-1]) for w in old['homogeneous_kernel_sparse']]
        assert list(map(str,projected))==z['inherited_restriction']['read']
        assert str(y)==z['inherited_restriction']['target_minus_particular']
        r,s=rank([t[:-1] for t in matrix]),rank(matrix)
        a0=z['linear_comparison']
        assert (r,s)==(a0['rank'],a0['augmented_rank'])
        if r==s:
            x=list(map(F,a0['particular']))
            assert all(dot(x,t[:-1])==t[-1] for t in matrix)
            ker=[dense(w) for w in a0['homogeneous_kernel_sparse']]
            assert len(ker)==rank(ker)==125-r and all(not dot(k,t[:-1]) for k in ker for t in matrix)
        else:
            w=list(map(F,z['separator']['weights']))
            assert not any(dot(w,[t[j] for t in matrix]) for j in range(125))
            assert dot(w,[t[-1] for t in matrix]) and str(dot(w,[t[-1] for t in matrix]))==z['separator']['target']
        doc.update(rank=r,augmented_rank=s,homogeneous_directions=125-r,exact_target=result['target'],
            nonzero_inherited_reads=sum(map(bool,projected)),residual_on_inherited_particular=str(y),
            all_cubic_terms_and_transposes_checked=True,
            combined_support={n:len(w) for n,w in combined.items()},
            pullback_support={k:len(v) for k,v in st['pullbacks'].items()},
            ordered_source_vectors_bound=True)
    else:
        assert len(z['rows'])==BASE_RANK and z['linear_comparison']==old_panel['linear_comparison']
        def dense(v):
            y=decode(v)
            return [y.get(k,F(0)) for k in ids]
        matrix=[dense(r['nonzero_left'])+[F(r['target'])] for r in z['rows']]
        fit=z['linear_comparison']
        x=list(map(F,fit['particular']))
        ker=[dense(w) for w in fit['homogeneous_kernel_sparse']]
        assert rank([t[:-1] for t in matrix])==rank(matrix)==BASE_RANK
        assert all(dot(x,t[:-1])==t[-1] for t in matrix)
        assert len(ker)==rank(ker)==INHERITED
        assert all(not dot(k,t[:-1]) for k in ker for t in matrix)
        doc.update(checked_common_substitution_rows=len(matrix),checked_kernel_vectors=len(ker))
        st=load(z['reusable_partial_work'])
        preserve(st)
        assert st['site']==z['target_coordinate'] and st['index']==SITE
        why,used,cost,cap=z['measured_blocker'][0]
        assert cap==15_000_000 and used==z['metered_total'] and used+cost>cap
        stage,i,*where=why
        if stage=='index bank':
            (cursor,)=where
            assert not st['physical_progress'] and st['complete']['combined']
            doc.update(cursor=cursor,label=stage,unfinished_bank=i,
                       bank_index_read_only=True,full_stencil_saved=True)
        else:
            label,cursor,key=where
            assert i==SITE
        if stage=='index bank':
            pass
        elif label in st['parts']:
            rec=st['parts'][label]
            assert rec['cursor']==cursor and rec['entries'][cursor][0]==key
            acc=decode(rec['accumulator'])
            ps={int(i):decode(v) for i,v in st['complete']['pairs'].items()}
            p0,p2=[load(m) for m in z['archived_pairs']]
            assert ps[0]==decode(p0['input_valuation0']) and ps[1]==decode(p0['input_valuation1'])
            assert ps[2]==decode(p2['input_valuation2'])
            assert all(r+16-m.bit_count()==rec['count']+2*rec['mode'] for r,u,m in acc)
            complete=[k for k,v in st['parts'].items() if v['cursor']==len(v['entries'])]
            tail=[]
            if label.startswith('triple:'):
                traversal=[f'triple:{s};{c}' for v in (3,2,1,0,-1) for s,c in CUBIC[v]]
                assert list(sorted(set(complete)&set(traversal)))==sorted(traversal[:traversal.index(label)])
                tail=traversal[traversal.index(label)+1:]
                s,c=map(int,label.removeprefix('triple:').split(';'))
                assert decode(rec['entries'])==ps[s] and (rec['count'],rec['mode'])==(5+2*s,c)
            doc.update(cursor=cursor,label=label,first_unread=rec['entries'][cursor],
                accumulator_nnz=len(acc),unread_in_factor=len(rec['entries'])-cursor,
                native_len=len(rec['entries']),complete_factors=complete,
                later_factors=tail,complete_pair_support={i:len(v) for i,v in ps.items()})
        else:
            assert label in st['physical_progress']
            rec=st['physical_progress'][label]
            assert rec['cursor']==cursor and rec['entries'][cursor][0]==key
            doc.update(cursor=cursor,label=label,first_unread=rec['entries'][cursor],
                       unread_in_read=len(rec['entries'])-cursor,partial_read_width=len(rec['partial']),
                       nonzero_partial_entries=sum(bool(F(c)) for c in rec['partial']),
                       completed_physical_reads=sorted(st['physical']),
                       pullback_support={k:len(v) for k,v in st['pullbacks'].items()},
                       combined_support={str(5+2*int(v)):len(y) for v,y in st['complete']['combined'].items()})
        doc.update(cap=cap,first_unpaid_cost=cost,rank=BASE_RANK,augmented_rank=BASE_RANK,
                   homogeneous_directions=INHERITED,unchanged_inherited_family=True)
    K.commit(a.out,doc)


if __name__=='__main__':
    main()
