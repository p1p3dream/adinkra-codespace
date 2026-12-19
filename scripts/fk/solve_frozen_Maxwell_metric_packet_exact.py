#!/usr/bin/env python3
"""Construct and solve the exact 22-column basis of the Maxwell metric response."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import decode_signed,encode_signed
from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump
from solve_frozen_physical_metric_anchor_quotient import sym_action
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from stage_frozen_Maxwell_complete_exact import exact_vector
from stage_frozen_Maxwell_next_recoupled import mask_actions


def roots(fixture,chart):
    F,R=root_matrices(J(fixture)); stages=[]
    for v,a in enumerate(SIM):
        A=tuple(a[j] for j in (3,1,2,0,4))
        if not v:A=tuple(-x for x in A)
        if A in POS:S,X,_=R[POS.index(A)][0]
        else:S,X,_=R[POS.index(tuple(-a for a in A))][1]
        assert not X[8]
        # The literal h bank has lower timelike index conventions.
        # The full symbol intertwiner check binds this conjugation.
        eta=lambda i:-1 if i==0 else 1
        X=[{j:c*eta(j)*eta(k) for j,c in row.items()} for k,row in enumerate(X)]
        stages.append((S,sym_action(X,chart)))
    return stages


def verify_geometry(h,x,y,ops):
    checks=[]
    for index,(S,V) in enumerate(ops):
        # Exact Gaussian integer pairs. Do not convert coefficients to float.
        out={}
        def add(k,r,i,c):
            a,b=out.get(k,(0,0))
            v,w=a+r*c,b+i*c
            if v or w:out[k]=v,w
            else:out.pop(k,None)
        for (m,k),r,i in zip(h,x,y,strict=True):
            if not r and not i:continue
            m,k,r,i=int(m),int(k),int(r),int(i)
            for t,c in mask_actions(m,S):add((t,k),r,i,c)
            for t,c in V[k].items():add((m,t),r,i,c)
        checks.append(len(out))
    return checks


def determinant(M):
    A=np.asarray(M,dtype=np.int64)%P
    n,m=A.shape; assert n==m
    z=1
    for j in range(n):
        can=np.flatnonzero(A[j:,j])
        assert len(can)
        v=j+int(can[0])
        if v!=j:A[[v,j]]=A[[j,v]];z=-z
        u=int(A[j,j])
        z=z*u%P
        A[j]=A[j]*pow(u,-1,P)%P
        A[j+1:]=(A[j+1:]-A[j+1:,j,None]*A[j])%P
    assert z
    return z


def build(fixture,metric,upper,solver,out):
    v=J(metric/'metric-rank'/'metric-packet-verdict.json')
    m=J(metric/'metric-rank'/'matrix.json')
    assert v['matrix_sha256']==sha(metric/'metric-rank'/'matrix.json')
    B=J(upper);b=next(x for x in B['sectors'] if x['sector']=='Maxwell')
    assert b['total_metric_quotient_dimension']==v['rank']==v['augmented_rank']==22
    p=metric/'metric-packet-layout'/'metric-packet-layout.npz'
    K=np.load(p);h=K['metric_coords']
    chart=[tuple(map(int,u)) for u in np.load(metric/'selector-bank'/'metric-selector-bank.npz')['metric_chart_fields']]
    ops=roots(fixture,chart)
    selected=v['selected_columns'];ind=v['independent_rows']
    R=metric/'exact-basis-vectors'
    record={}
    cols=[]
    j0=0
    for d,w0 in enumerate(m['source_widths'],1):
        positions=[(j,j-j0) for j in selected if j0<=j<j0+w0]
        j0+=w0
        if not positions:continue
        g=33-2*d
        f=metric/'staged'/f'p{d}'
        s=J(f/'band-stage.json'); t=J(f/'residuals.json')
        assert t['operand_sha256']==sha(f/'band-stage.json')
        r=f/'residuals.npz';assert t['field_output_sha256']==sha(r)
        A=np.load(r)['metric']
        q=f/'metric-gauge.npz'
        assert sha(q)==s['files'][q.name]
        D=np.load(q)
        assert D['sector_ends'].tolist()==[len(h)]
        md=int(D['denominator'])
        W=np.fromfile(f/'source-keys.u32',dtype='<u4').reshape(-1,3)
        fr=s['frame_rows']; fw=s['frame_width']
        Z=(W[:fr,0].astype(np.uint64)<<9)|W[:fr,1]
        assert np.all(Z[1:]>Z[:-1])
        P0=D['offsets']; ix=D['indices'];real=D['real'];imag=D['imag']
        def job(k):
            column,j=k
            X=np.zeros(len(W),dtype=object)
            evidence={}
            if j>=fw:
                p=metric/'literal-scale'/'literal-scale.json';a=J(p)
                ent=next(x for x in a['cases'] if x['momentum_degree']==d);p=p.parent/ent['operand']
                assert sha(p)==ent['sha256']==s['input_sources']['literal_scalar_sha256']
                z=np.load(p);assert np.array_equal(z['masks'],W[fr:,0])
                X[fr:]=z['values'][:,j-fw];den=1
                evidence['exact_scale_sha256']=sha(p)
            elif d==9:
                p=metric/'H15'/'H15-exact-frame.npz'
                assert sha(p)==s['input_sources']['direct_frame_sha256']
                z=np.load(p);assert np.array_equal(z['coordinates'],W[:fr])
                X[:fr]=decode_signed(z)[:,j];den=1
                evidence['exact_direct_frame_sha256']=sha(p)
            else:
                p=t['transport_proofs'][j]
                e=metric/f'H{g}'/f"H{p['block']}"
                sel=J(e/'device-selection.json')
                data=next(x for x in sel['selected'] if x['trial']==p['trial'])
                tr=J(e/'transfer-plan.json')
                seed=dict(rational_plan=e/data['rational'],rational_plan_sha256=data['rational_sha256'])
                ids,a,receipt=exact_vector(seed,tr,e/tr['exact_short_plan'],solver,R/f'col{column:03d}',p)
                id=np.searchsorted(Z,ids)
                assert np.all(id<fr) and np.array_equal(Z[id],ids)
                X[id]=decode_signed(a)
                den=int(receipt['exact_denominator'])
                evidence['exact_projector']=receipt
            den*=md
            def contract(z):
                u=np.zeros(len(P0)-1,dtype=object);active=np.diff(P0)>0
                if active.any():
                    u[active]=np.add.reduceat(z.astype(object)*X[ix],P0[:-1][active])
                return u
            x,y=contract(real),contract(imag)
            check=((x+16*y)%P*pow(den,-1,P))%P
            assert np.array_equal(check,A[:,j].astype(np.int64)%P),column
            t0=verify_geometry(h,x,y,ops)
            assert t0==[0]*5,(column,t0)
            return x,y,den,dict(column=column,degree=d,exact_root_residual_counts=t0,
                 denominator=str(den),modular_row_parity=len(h),**evidence)
        with ThreadPoolExecutor(max_workers=5) as e:
            got=list(e.map(job,positions))
        for x,y,k,t0 in got:
            cols.append((x,y,k));record[str(t0['column'])]=t0
    assert list(map(int,record))==selected and len(cols)==22
    re=np.array([x for x,y,k in cols],dtype=object).T
    im=np.array([y for x,y,k in cols],dtype=object).T
    den=[k for x,y,k in cols]
    a=((re[ind]+16*im[ind])%P*np.array([pow(k,-1,P) for k in den]))%P
    det=determinant(a)
    out.mkdir(parents=True,exist_ok=True)
    f=out/'metric-basis-exact.npz'
    E={}
    for p,x in (('real',re),('imag',im)):
        E.update({p+'_'+k:v for k,v in encode_signed(x.flat,x.shape).items()})
    np.savez_compressed(f,coordinates=h,**E)
    dump(out/'metric-basis-exact.json',dict(schema='11d-Maxwell-literal-metric-chart-rank-minor-exact-v1',
           exact_rank_lower_bound=22,abstract_parabolic_dimension=22,
           actual_basis_satisfies_metric_roots=True,metric_tensor_index_convention='time-index signature conjugation',
           selected_rows=ind,selected_columns=selected,nonzero_minor_mod257=det,exact_denominators=list(map(str,den)),
           exact_full_rows_checked_per_column=len(h),columns=record,operand_sha256=sha(f),
           exact_upper_bound_sha256=sha(upper),finite_verdict_sha256=sha(metric/'metric-rank'/'metric-packet-verdict.json')))
    print('22 exact independent literal metric columns; minor',det,flush=True)


def solve(metric,selector,matter,out):
    from reconstruct_frozen_Maxwell_degree31 import gaussian_solve,numbers,evaluate
    B=J(metric/'metric-basis-exact.json')
    Qs=J(selector)
    M=J(matter)
    assert B['exact_rank_lower_bound']==22 and Qs['characteristic_zero_all_32']
    assert M['characteristic_zero_verified'] and M['exact_normalization_value']==-2
    p=metric/'metric-basis-exact.npz'; assert sha(p)==B['operand_sha256']
    A=np.load(p)
    decode=lambda tag:decode_signed({k.removeprefix(tag+'_'):A[k] for k in A.files if k.startswith(tag+'_')})
    real,imag=decode('real'),decode('imag')
    rows=B['selected_rows']
    q=Qs['metric_pivots']
    assert rows==[v[0] for v in q]
    den=list(map(int,B['exact_denominators']))
    b=[(Q(r),Q(i)) for j,r,i in q]
    s=[[(Q(int(real[k,j]),n),Q(int(imag[k,j]),n)) for j,n in enumerate(den)] for k in rows]
    x=gaussian_solve(s,b); D=dict(enumerate(x))
    assert all(evaluate(r,D)==a for r,a in zip(s,b,strict=True))
    assert len(real)==len(Qs['full_metric_coordinates'])==5908
    errors=[]
    for k,j,a in Qs['full_metric_coordinates']:
        u=[(Q(int(real[k,t]),n),Q(int(imag[k,t]),n)) for t,n in enumerate(den)]
        r,i=evaluate(u,D)
        if (r,i)!=(Q(j),Q(a)):errors.append(int(k))
    if errors:
        dump(out,dict(schema='11d-Maxwell-selected-metric-span-exact-mismatch-v1',
           verified_selected_pivots=22,exact_matching_rows=5908-len(errors),
           nonmatching_rows=errors,rank_423_in_characteristic_zero_not_decided=True))
        raise AssertionError(('full metric mismatch',len(errors)))
    dump(out,dict(schema='11d-frozen-Maxwell-full-pure-generator-exact-v1',
         characteristic_zero=True,metric_selected_rank=22,coefficient_basis=B['selected_columns'],
         metric_combination=numbers(D),lower_matter_equations=M['exact_constraint_rows'],
         all_32_selector_rows=Qs['selector_rows'],trace_rows=Qs['trace_rows'],
         top_normalization=-2,matter_bottom=M['exact_bottom_normalization'],
         hashes=dict(metric_basis=sha(metric/'metric-basis-exact.json'),selector=sha(selector),matter=sha(matter)),
         full_metric_matching_rows=5908,
         scope='Exact equality on the literal fourth-plane null chart. Promotion to a global statement additionally requires identifying the actual output covariance and support of the literal metric bank. Not off-shell F or K.'))
    print('explicit exact solution of 5908 literal second-packet metric rows',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for name,ks in (('build',('fixture','metric','upper','solver','out')),
                    ('solve',('metric','selector','matter','out'))):
        f=q.add_parser(name)
        for k in ks:f.add_argument(k,type=Path)
    v=vars(p.parse_args());globals()[v.pop('act')](**v)
