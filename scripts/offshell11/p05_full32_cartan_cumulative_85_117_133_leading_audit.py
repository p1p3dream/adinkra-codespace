#!/usr/bin/env python3
"""Audit the two-site three-root leading block without relaunching a contraction."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('receipt','chart','domain'):
        p.add_argument(k,type=Path)
    p.add_argument('--carry',type=Path)
    p.add_argument('--carry-audit',type=Path)
    a=p.parse_args()
    raw,old,dom=[f.read_bytes() for f in (a.receipt,a.chart,a.domain)]
    d,c,b=map(json.loads,(raw,old,dom))
    assert d['chart_receipt']==sha256(old).hexdigest() and d['full_original_domain']==sha256(dom).hexdigest()
    labels=[(v['count'],v['radical_lambda_degree'],j) for v in b['literal_regular_blocks']
            for j in range(v['plus_free'])]+[('pole',0),('pole',1)]
    assert labels==list(map(tuple,d['column_ids'])) and len(labels)==len(set(labels))==125
    assert d['roots']==[85,117,133] and d['starting_constraints']==0
    assert d['no_smaller_pencil_rows_or_affine_constraints']
    assert d['lower_layer']==dict(order=-3,count=-1,absent_by_grade=True,all_input_equations_regular=True)
    t=d['target']
    assert t['order']==-2 and t['count']==1 and t['r']==0 and t['dimension']==2
    assert t['sites']==[[1,*s] for s in c['leading_evaluation_sites']]
    assert t['evaluation_matrix']==c['leading_evaluation_matrix']
    assert rank([list(map(F,r)) for r in t['evaluation_matrix']])==2
    assert d['operator_terms']==dict(cubic=[[0,1,1],[1,0,1],[1,1,0],[1,1,1]],quadratic=[[1,1]],linear=[])
    source=d['actual_source_binding']
    assert source['wave']==c['actual_physical_binding'] and source['pole_receipt']==c['pole_receipt']
    for meta in source['ordered_count7_heads'].values():
        assert sha256(a.receipt.with_name(meta['file']).read_bytes()).hexdigest()==meta['sha256']
    assert 0<=d['metered_total']<=15_000_000
    def load(meta):
        z=a.receipt.with_name(meta['file']).read_bytes()
        assert sha256(z).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(z))
    def unpack(x):
        y={tuple(k):F(z) for k,z in x}
        assert len(y)==len(x) and all(y.values())
        return y
    def coeff(x):
        y=unpack(x['nonzero_left'])
        assert set(y)<=set(labels)
        return [y.get(k,F(0)) for k in labels]+[F(x['target'])]
    def add(*vals):
        out={}
        for v in vals:
            for k,x in v.items():
                y=out.get(k,0)+x
                if y:
                    out[k]=y
                else:
                    out.pop(k,None)
        return out
    resume={}
    prev=None
    assert (a.carry is None)==(a.carry_audit is None)
    if a.carry is not None:
        r0,r1=a.carry.read_bytes(),a.carry_audit.read_bytes()
        prev,proof=map(json.loads,(r0,r1))
        assert d['carry_receipt']==proof['receipt']==sha256(r0).hexdigest()
        assert d['carry_audit']==sha256(r1).hexdigest()
        assert prev['target']==t and prev['column_ids']==d['column_ids']
        prelen=len(prev['rows'])
        assert prelen==proof['rows'] and prelen in (0,1)
        assert d['rows'][:prelen]==prev['rows']
        assert prev['metered_total']==(15000000 if prelen else 14999993)
        assert all(d['row_artifacts'][str(j)]==prev['row_artifacts'][str(j)] for j in range(prelen))
        cert=d['native_resume_certificate']
        assert cert['ancestor']==d['partial_ancestor']==prev['reusable_partial_work']['sha256']
        orig=load(prev['reusable_partial_work'])
        assert not orig['physical'] and not orig['physical_progress']
        assert orig['index']==prelen and orig['site']==cert['site']==t['sites'][prelen]
        factors=orig['stencil_parts']
        done={'0,1','0,1,1','1,0','1,0,1','1,1','1,1,0'}
        if prelen:
            done.remove('1,1,0')
            label,off,n,acc,k0,z0='1,1,0',1284,1319,1708,[0,67,65444],'-1'
        else:
            label,off,n,acc,k0,z0='1,1,1',626,2696,11075,[2,88,57337],'-4'
        assert set(cert['completed_factors_reused'])==done
        assert all(factors[k]['cursor']==len(factors[k]['entries']) for k in done)
        assert set(factors)==done|{label} and cert['label']==label
        v=factors[label]
        assert cert['cursor']==v['cursor']==off and cert['native_len']==len(v['entries'])==n
        assert cert['accumulator_nnz']==len(v['accumulator'])==acc
        assert v['entries'][off]==[cert['first_unread'],cert['coefficient']]==[k0,z0]
        for k in ('0,1,1','1,0,1','1,1,0','1,1,1'):
            if k in factors:
                assert unpack(factors[k]['entries'])==unpack(factors[k[:3]]['accumulator'])
        assert unpack(factors['1,0']['entries'])==unpack(factors['1,1']['entries'])
        if str(prelen) in d['row_artifacts']:
            art=load(d['row_artifacts'][str(prelen)])
            assert all(art['factors'][k]==factors[k]['accumulator'] for k in done)
            assert unpack(art['outer']['0'])==unpack(factors['0,1']['entries'])
            assert unpack(art['outer']['1'])==unpack(factors['1,1']['entries'])
        resume.update(inherited_partial_receipt=cert['ancestor'],
                      resume_native_cursor=off,reused_factor_count=len(done),
                      inherited_rows=prelen)
    A=[]
    for str_i,meta in d['row_artifacts'].items():
        i=int(str_i)
        x=load(meta)
        assert x['site']==t['sites'][i] and x['index']==i
        assert set(x['factors'])=={'0,1','1,0','1,1','0,1,1','1,0,1','1,1,0','1,1,1'}
        z={k:unpack(v) for k,v in x['factors'].items()}
        for k,v in z.items():
            n=1+2*sum(map(int,k.split(',')))
            assert all(r+16-m.bit_count()==n for r,u,m in v)
        u0,u1,q=[unpack(x[k]) for k in ('triple_input_order0','triple_input_order1','square_input_order0')]
        assert u0==add(z['0,1,1'],z['1,0,1'],z['1,1,0']) and u1==z['1,1,1'] and q==z['1,1']
        assert d['pricing_by_site'][str_i]['final_support']==list(map(len,(u0,u1,q)))
    for i,r in enumerate(d['rows']):
        assert r['index']==i and r['target_coordinate']==t['sites'][i] and r['order']==-2
        assert r['linear_is_structurally_zero'] and str(i) in d['row_artifacts']
        T=coeff(r['cubic'])
        Q=coeff(r['quadratic'])
        z=coeff(r)
        assert z==[x-80*y for x,y in zip(T,Q)]
        for tag,orig in [('cubic',T),('quadratic',Q)]:
            read=r['component_vectors']
            v={}
            for n in (3,5,7):
                d0,h0=[list(map(F,read[f'{tag}:{n}:{k}'])) for k in ('direct','section')]
                assert len(d0)==len(h0)=={3:3,5:34,7:55}[n]
                v[n]=[x-y for x,y in zip(d0,h0)]
            assert [orig[j] for j,k in enumerate(labels) if k[0]==5]==v[5]
            assert [orig[j] for j,k in enumerate(labels) if k[0]==7]==v[7]
            assert not any(orig[j] for j,k in enumerate(labels) if k[0]==9)
            assert orig[-3:]==[-v[3][0],-v[3][1],v[3][2]]
        A.append(z)
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    m,n=(rank([r[:-1] for r in A]),rank(A)) if A else (0,0)
    if prev is not None and prev['rows']:
        first=A[0]
        co=prev['linear_comparison']
        assert co['rank']==co['augmented_rank']==1
        x=list(map(F,co['particular']))
        assert len(x)==125 and dot(x,first[:-1])==first[-1]
        old=[]
        ix={k:i for i,k in enumerate(labels)}
        for y in co['homogeneous_kernel_sparse']:
            u=[F(0)]*125
            for k,z in y:
                u[ix[tuple(k)]]=F(z)
            assert not dot(u,first[:-1])
            old.append(u)
        assert len(old)==rank(old)==124
        R=[[dot(u,r[:-1]) for u in old]+[r[-1]-dot(x,r[:-1])] for r in A[1:]]
        r0,a0=(rank([r[:-1] for r in R]),rank(R)) if R else (0,0)
        assert (m,n)==(1+r0,1+a0)
        resume.update(all_inherited_directions_checked=124,coefficient_rank_increment=r0,
                      augmented_rank_increment=a0,identical_full_leading_rows=len(A)==2 and A[0]==A[1])
    if A:
        s=d['linear_comparison']
        assert (m,n)==(s['rank'],s['augmented_rank'])
        if d['gate_decided']:
            w=list(map(F,d['separator']['weights']))
            assert len(w)==len(A) and not any(dot(w,[r[j] for r in A]) for j in range(125))
            assert dot(w,[r[-1] for r in A])==F(d['separator']['target'])!=0
        else:
            x=list(map(F,s['particular']))
            assert len(x)==125 and all(dot(x,r[:-1])==r[-1] for r in A)
            H=[]
            ix={k:i for i,k in enumerate(labels)}
            for y in s['homogeneous_kernel_sparse']:
                v=[F(0)]*125
                for k,z in y:
                    v[ix[tuple(k)]]=F(z)
                assert not any(dot(v,r[:-1]) for r in A)
                H.append(v)
            assert len(H)==rank(H)==125-m
    assert d['remaining_leading_sites']==t['sites'][len(A):]
    assert d['leading_layer_complete']==(len(A)==2)
    partial={}
    if 'reusable_partial_work' in d:
        v=load(d['reusable_partial_work'])
        assert v['site']==t['sites'][v['index']]==t['sites'][len(A)]
        for s in v['stencil_parts'].values():
            assert 0<=s['cursor']<=len(s['entries'])
            unpack(s['accumulator'])
        for s in v['physical_progress'].values():
            assert 0<=s['cursor']<=len(s['entries'])
        stage=d['measured_blocker'][0][0]
        if isinstance(stage,list) and stage[0]=='literal ordered inner term':
            _,i,k,j,first=stage
            s=v['stencil_parts'][k]
            assert i==v['index'] and s['cursor']==j and s['entries'][j][0]==first
            closed={tag:unpack(p0['accumulator']) for tag,p0 in v['stencil_parts'].items()
                    if p0['cursor']==len(p0['entries'])}
            partial.update(partial_stage=k,native_cursor=j,native_term_count=len(s['entries']),
                first_unread_key=first,first_unread_coefficient=s['entries'][j][1],
                partial_covector_terms=len(s['accumulator']),completed_factors=sorted(closed))
            if all(x in closed for x in ('0,1,1','1,0,1','1,1,0','1,1')):
                U=add(*(closed[x] for x in ('0,1,1','1,0,1','1,1,0')))
                Q=closed['1,1']
                partial.update(complete_input_order_zero_cubic_terms=len(U),
                    complete_input_order_zero_full_product_terms=len(add(U,{k:-80*x for k,x in Q.items()})))
    print(json.dumps(dict(schema='p05-cumulative-85-117-133-leading-independent-audit-v1',
        receipt=sha256(raw).hexdigest(),rows=len(A),columns=125,rank=m,augmented_rank=n,
        homogeneous_directions=125-m,first_target_chart_rank=2,lowest_order=-2,
        leading_layer_complete=d['leading_layer_complete'],exact_separator=d['gate_decided'],
        prior_constraints=0,ordered_stencils_checked=len(d['row_artifacts']),
        no_cochain_reads_replayed=True,**resume,**partial),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
