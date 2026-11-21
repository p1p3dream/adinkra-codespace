#!/usr/bin/env python3
"""Bounded Gaussian reconstruction of the full selected Maxwell metric target."""
import argparse
from fractions import Fraction
from math import prod
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha
from seal_frozen_Maxwell_B5_frame import dump
from verify_frozen_Maxwell_176_full_residual_gpu import imag,prime


def prepare(matter,selector,metric,out):
    M=matter/'full-exact-plan.json'
    R=J(M);C=J(matter/'capacity.json');S=J(matter/'sealed-pure-Maxwell-exact.json')
    assert S['characteristic_zero_verified'] and R['inputs']['capacity']==sha(matter/'capacity.json')
    assert S['replay_input_hashes']['plan']==sha(M)
    X=J(selector/'full-selector.json')
    U=J(selector/'full-selector-mod257.json')
    assert X['operand_sha256']==sha(selector/'full-selector.npz')==U['selector_operand_sha256']
    assert U['all_charges']==32 and not U['nonzero_selector_residual']
    g=metric/'metric-packet-verdict.json';v=J(g)
    assert v['rank']==v['augmented_rank']==22 and len(v['independent_rows'])==22
    G=np.load(selector/'full-selector.npz')
    ds=int(G['psi_denominator']);dl=int(G['coupling_denominator'])
    D=int(C['denominator']['A3'])
    L=int(R['integral_coefficient_l1'])
    cap=int(C['absolute_numerator_bound']['A3'])*L*int(X['bound'])
    pp=[];Product=1
    for p in range((1<<21)-3,1<<20,-4):
        if prime(p) and all(x%p for x in (ds,dl,D,8192)):
            pp.append(p);Product*=p
            if Product>2*cap:break
    assert Product>2*cap
    idx=v['independent_rows']
    assert sorted(set(idx))==idx and max(idx)<X['metric_quotient_rows']
    dump(out,dict(schema='11d-frozen-Maxwell-full-selector-CRT-plan-v1',
        primes=pp,product=str(Product),residue_bound=str(cap),A3_denominator=D,
        source_denominator=R['common_source_denominator'],metric_pivot_rows=idx,
        Q_square=G['Q_square'].tolist(),psi_denominator=ds,coupling_denominator=dl,
        hashes=dict(matter_plan=sha(M),matter_seal=sha(matter/'sealed-pure-Maxwell-exact.json'),
        matter_capacity=sha(matter/'capacity.json'),selector=sha(selector/'full-selector.npz'),metric_pivot=sha(g))))
    print(len(pp),'selector prime pairs; product',Product.bit_length(),'bound',cap.bit_length(),flush=True)


def run(prior,weights,matter,selector,plan,library,out,all_coordinates=False):
    import torch
    from build_frozen_Maxwell_gaussian_bank_gpu import build
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays
    from verify_frozen_Maxwell_176_full_residual_gpu import Routes,combined_source

    R=J(plan); M=matter/'full-exact-plan.json'; F=J(M); P0=J(matter/'packet.json')
    assert sha(M)==R['hashes']['matter_plan']
    assert sha(matter/'sealed-pure-Maxwell-exact.json')==R['hashes']['matter_seal']
    part=J(matter/'source-partitions.json')
    assert part['packet_sha256']==sha(matter/'packet.json')==F['inputs']['packet']
    f=selector/'full-selector.npz'; assert sha(f)==R['hashes']['selector']
    X=all_arrays(f)
    C=all_arrays(matter/'weighted-packet.npz')
    assert sha(matter/'weighted-packet.npz')==P0['hashes']['weighted-packet.npz']
    assert np.array_equal(C['A3_rows'],X['matter_a3_coords'])
    raw=C.pop('signed_limbs')
    a,b=0,0
    parts=[]
    coeff=[(j,int(r),int(i)) for j,r,i in F['coefficients']]
    for nr,nc in part['ordered_part_shapes']:
        u=raw[a:a+nr]
        assert not np.any(u[:,:b]) and not np.any(u[:,b+nc:])
        cs=[v for v in coeff if b<=v[0]<b+nc]
        q=np.ascontiguousarray(u[:,[j for j,_,_ in cs],:]).view(np.int32)
        parts.append((torch.from_numpy(q).cuda(),cs))
        a+=nr;b+=nc
    assert [a,b]==part['source_shape']
    del raw,u,q
    route=Routes(matter,C,a,library,integral=True)
    S=all_arrays(prior/'stage.npz'); W=all_arrays(weights)
    basis,bank=build(S,W,prior)
    assert int(bank['denominator'])==R['A3_denominator']
    interface={
        'psi':len(X['matter_a3_coords']),'metric':len(X['psi_quotient_coords']),
        'residual':len(X['metric_coords'])+len(X['psi_quotient_coords']),
        'trace':len(X['metric_coords']),
    }
    gates={}
    for k,n in interface.items():
        ptr=X[k+'_ptr']; idx=X[k+'_ix'].astype(np.int64)
        assert len(ptr)>0 and ptr[0]==0 and ptr[-1]==len(idx)
        assert int(idx.max(initial=-1))<n
        assert int(np.diff(ptr).max(initial=0))*(2**20)**2<2**53
        gates[k]=(tuple(torch.from_numpy(X[k+t].astype(np.int64)).cuda() for t in (
            '_ptr','_ix','_re','_im')),n,len(ptr)-1,int(np.diff(ptr).max(initial=0)))
    def op(k,v,D):
        (ptr,ix,r,i),n,m,bound=gates[k]
        assert len(v)==n
        D.max_dot_bound=max(D.max_dot_bound,bound*D.m**2)
        co=D.center(r+D.i*i).double()
        c=torch.sparse_csr_tensor(ptr,ix,co,size=(m,n),device='cuda')
        return D.center(torch.sparse.mm(c,D.center(v.reshape(-1,1)).double())[:,0]).to(torch.int64)
    m=len(X['metric_coords'])
    pivot=torch.tensor(R['metric_pivot_rows'],dtype=torch.int64,device='cuda')
    out.mkdir(parents=True,exist_ok=True)
    op_hashes=dict(plan=sha(plan),plan_source=sha(M),bank=bank['denominator'],library=sha(library),
                selector=sha(f),routes=sha(matter/'A3-routes.bin'),offsets=sha(matter/'A3-route-offsets.u64'))
    den=int(R['source_denominator'])
    for p in R['primes']:
        i=imag(p)
        for v in (i,p-i):
            dst=out/f'{p}-{v}.json'
            if dst.exists():
                assert J(dst)['inputs']==op_hashes
                continue
            D=Device(p,v,wide=True)
            source=combined_source(D,parts,coeff)
            A=route.gaussian(D,basis,source,bank['denominator'])[:,0]
            assert int(A[0].item())%p==(-2*den)%p
            y=op('psi',A,D)
            h=op('metric',y,D)
            r=op('residual',torch.cat((h[:m],y)),D)
            t=op('trace',h[:m],D)
            nc=[int(torch.count_nonzero(z).item()) for z in (h[m:],r,t)]
            assert nc==[0,0,0],(p,v,nc)
            assert D.max_dot_bound<2**53
            hv=((h[pivot]*(R['A3_denominator']%p))%p).cpu().tolist()
            all_h={}
            if all_coordinates:
                all_h['full_metric_numerators']=((h[:m]*(R['A3_denominator']%p))%p).cpu().tolist()
            dump(dst,dict(schema='11d-Maxwell-full-metric-selector-field-v1',prime=p,imag=v,inputs=op_hashes,
                 structural_forbidden_rows=len(h)-m,selector_rows=len(r),trace_rows=len(t),nonzero=nc,
                 determinant_rank_pivots=R['metric_pivot_rows'],pivot_metric_numerators=hv,
                 exact_dot_upper_bound=D.max_dot_bound,**all_h))
            print(p,v,'selector zero',list(map(len,(h[m:],r,t))),flush=True)


def seal(plan,fields,out,all_coordinates=False):
    R=J(plan); used=R['primes']; B=int(R['residue_bound'])
    assert len(set(used))==len(used) and all(prime(p) for p in used)
    assert prod(used)==int(R['product'])>2*B
    pivots=R['metric_pivot_rows']
    rows=pivots
    if all_coordinates:
        n=len(J(fields/f'{used[0]}-{imag(used[0])}.json')['full_metric_numerators'])
        assert n==5908
        rows=list(range(n))
    re=[0]*len(rows); im=[0]*len(rows);M=1;cert={};suffix=None;authority=None
    for p in used:
        i=imag(p);z=[]
        for j in (i,p-i):
            q=fields/f'{p}-{j}.json';r=J(q)
            assert r['nonzero']==[0,0,0] and r['prime']==p and r['imag']==j
            assert r['inputs']['plan']==sha(plan)
            assert r['exact_dot_upper_bound']<2**53
            assert len(r['pivot_metric_numerators'])==len(pivots) and r['determinant_rank_pivots']==pivots
            s=(r['structural_forbidden_rows'],r['selector_rows'],r['trace_rows'])
            if suffix is None:suffix=s;authority=r['inputs']
            assert suffix==s and authority==r['inputs']
            if all_coordinates:
                h=r['full_metric_numerators'];assert len(h)==len(rows)
                assert [h[k] for k in pivots]==r['pivot_metric_numerators']
                z.append(h)
            else:z.append(r['pivot_metric_numerators'])
            cert[f'{p}-{j}']=sha(q)
        r0=[(v+w)*pow(2,-1,p)%p for v,w in zip(*z,strict=True)]
        s0=[(v-w)*pow(2*i,-1,p)%p for v,w in zip(*z,strict=True)]
        inv=pow(M,-1,p)
        re=[u+M*((v-u)*inv%p) for u,v in zip(re,r0,strict=True)]
        im=[u+M*((v-u)*inv%p) for u,v in zip(im,s0,strict=True)]
        M*=p
    def signed(a): return a-M if a>M//2 else a
    re,im=[signed(a) for a in re],[signed(a) for a in im]
    assert max(map(abs,re+im))<=B
    D=R['A3_denominator']*R['psi_denominator']*R['coupling_denominator']*int(R['source_denominator'])
    x,y=R['Q_square']
    coeff=[(Fraction(-a*x-b*y,D*(x*x+y*y)),Fraction(a*y-b*x,D*(x*x+y*y))) for a,b in zip(re,im,strict=True)]
    # h = -H/Q, including the scalar denominator.
    assert any(a or b for a,b in coeff)
    table=[(j,str(a),str(b)) for j,(a,b) in zip(rows,coeff,strict=True)]
    norm=dict(metric_pivots=table) if not all_coordinates else dict(
        metric_pivots=[table[j] for j in pivots],full_metric_coordinates=table)
    dump(out,dict(schema='11d-Maxwell-full-metric-selector-exact-verification-v1',
         characteristic_zero_all_32=True,forbidden_rows=suffix[0],selector_rows=suffix[1],trace_rows=suffix[2],
         product_bits=M.bit_length(),bound_bits=B.bit_length(),full_field_hashes=cert,authority=authority,
         scope='Exact shell. This does not produce the off-shell gauge arrow.',**norm))
    print('all selector, forbidden support and trace rows are exact zero:',suffix,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for n,seq in (('prepare',('matter','selector','metric','out')),
        ('run',('prior','weights','matter','selector','plan','library','out')),
        ('seal',('plan','fields','out'))):
        a=q.add_parser(n)
        for k in seq:a.add_argument(k,type=Path)
        if n in ('run','seal'):a.add_argument('--all-coordinates',action='store_true')
    a=vars(p.parse_args());globals()[a.pop('act')](**a)
