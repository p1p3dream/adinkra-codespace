#!/usr/bin/env python3
"""Reconstruct the signed literal pivot-row operator once, before source evaluation."""
import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_bands import wide_cartan_bank
from run_frozen_flat_top_leading import load,put,sh
from verify_frozen_flat30_rational_literal import literal_bound


def build(prior,template,out):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import phase_table
    from frozen_Maxwell_signed_limbs import encode_signed
    out.mkdir(parents=True,exist_ok=True)
    f=template/'band-stage.json'; S=load(f)
    assert S['literal_pivots_sha256'] and sh(prior/'stage.npz')==S['prior_sha256']
    for k,h in S['output_sha256'].items():assert sh(template/k)==h
    assert sh(template/'A3-routes.bin')==load(template/'band-device.json')['routes_sha256']
    U=np.load(template/'operands.npz')
    rows=U['A3_by_word']; ok=U['A3_by_word_valid']; R=U['rhs'];V=U['V3']
    Z=np.load(prior/'stage.npz')
    cols=(template/'source-keys.u32').stat().st_size//12
    B=literal_bound(prior,template,U,1,0); limit=int(B['A3_residual_bound']); den=B['A3_denominator']
    off=np.fromfile(template/'A3-route-offsets.u64',dtype='<u8')
    x=np.memmap(template/'A3-routes.bin',mode='r',dtype='<i4',shape=(int(off[-1]),3))
    assert len(off)==len(rows)+1
    form=[]; field=[]; source=[]; operators=[]; phase=[]
    for j,(a,b) in enumerate(zip(off[:-1],off[1:],strict=True)):
        for c,r in rows[j][ok[j]]:
            t=x[a:b];n=len(t)
            form.append(np.full(n,c,dtype=np.int32));field.append(np.full(n,r,dtype=np.int32))
            source.append(t[:,1]);operators.append(t[:,0]);phase.append(t[:,2])
    form,field,source,operators,phase=map(np.concatenate,(form,field,source,operators,phase))
    assert np.all((0<=source)&(source<cols))
    key,inv=np.unique(field.astype(np.int64)*cols+source,return_inverse=True)
    gf,gi,go,gp=(torch.tensor(a,device='cuda',dtype=torch.int64) for a in (form,inv,operators,phase))
    real=np.zeros(len(key),dtype=object);imag=real.copy();product=1
    fields=[]
    def one(p,i):
        d=Device(p,i,wide=True)
        C=wide_cartan_bank(d,prior,Z,V,int(U['V3_den']))
        v=C[gf,go].to(torch.int64)
        w=phase_table(d)[4+gp].to(torch.int64)
        z=(v*w)%p
        y=torch.zeros(len(key),dtype=torch.int64,device='cuda')
        y.index_add_(0,gi,z)
        return (((y%p)*(den%p))%p).cpu().numpy()
    for p in range(2092801,2**21,4):
        if den%p==0 or any(p%k==0 for k in range(3,int(p**0.5)+1,2)):continue
        i=next(z for a in range(2,100) if (z:=pow(a,(p-1)//4,p))**2%p==p-1)
        a=one(p,i);b=one(p,p-i)
        u=(a+b)*pow(2,-1,p)%p
        v=(a-b)*pow(2*i,-1,p)%p
        e=pow(product,-1,p)
        real+=product*((u-real)*e%p)
        imag+=product*((v-imag)*e%p)
        product*=p
        fields.append(dict(prime=p,imag=i))
        print('exact pivot-row operator modulus',product.bit_length(),flush=True)
        if product>2*limit:break
    assert product>2*limit
    real=np.where(real>product//2,real-product,real)
    imag=np.where(imag>product//2,imag-product,imag)
    assert max(map(abs,real))<=limit and max(map(abs,imag))<=limit
    cap=max(abs(x)+abs(y) for x,y in zip(real,imag,strict=True))
    nonzero=(real!=0)|(imag!=0)
    key=key[nonzero]; real=real[nonzero];imag=imag[nonzero]
    z=np.load(template/'metric-gauge.npz')
    m=len(z['offsets'])-1; n=len(R)
    off=np.r_[z['offsets'],int(z['offsets'][-1])+np.cumsum(np.bincount(key//cols,minlength=n))]
    f2=out/'literal-square-operator.npz'
    coeff={}
    for k,v in (('real',real),('imag',imag)):
        a=encode_signed(np.r_[z[k],v])
        for kind,values in a.items():coeff[k+'_'+kind]=values
    np.savez_compressed(f2,offsets=off,indices=np.r_[z['indices'],key%cols].astype(np.int32),
        **coeff,
        denominators=np.r_[np.full(m,int(z['denominator']),dtype=np.int64),np.full(n,den,dtype=np.int64)],
        rhs=np.vstack((np.zeros((m,2),dtype=np.int64),R)),shape=np.array([m+n,cols],dtype=np.int64))
    put(out/'literal-square-operator.json',dict(input_stage_sha256=sh(f),
        source_coordinates_sha256=S['output_sha256']['source-keys.u32'],
        literal_pivots_sha256=S['literal_pivots_sha256'],operator_sha256=sh(f2),
        geometric_A3_route_sha256=sh(template/'A3-routes.bin'),metric_rows=m,A3_rows=n,
        bound_per_coordinate=str(limit),prime_product=str(product),fields=fields,
        exact_nonzero_A3_terms=len(real),maximum_reconstructed_A3_l1=cap))


def evaluate(cache,X,p,i):
    import torch
    from frozen_Maxwell_signed_limbs import reduce_signed
    from run_frozen_Maxwell_degree31_gpu import Device
    Z=np.load(cache/'literal-square-operator.npz')
    Q=load(cache/'literal-square-operator.json')
    assert sh(cache/'literal-square-operator.npz')==Q['operator_sha256']
    n,m=map(int,Z['shape']); assert len(X)==m
    G={k:Z[k] for k in ('offsets','indices')}
    for k in ('real','imag'):
        G[k]=reduce_signed({s:Z[k+'_'+s] for s in ('values','signed_limbs') if k+'_'+s in Z},p)
    assert 0<=X.min(initial=0) and X.max(initial=0)<p
    h=p//2
    bound=int(np.diff(G['offsets']).max(initial=0))*h**2+h
    D=Device(p,i,wide=bound>=2**24)
    assert bound<D.dot_limit
    dtype=torch.float64 if D.wide else torch.float32
    vals=(G['real'].astype(np.int64)+i*G['imag'].astype(np.int64)+h)%p-h
    A=torch.sparse_csr_tensor(D.data(G['offsets']),D.data(G['indices'].astype(np.int64)),
        D.data(vals).to(dtype),size=(n,m),device='cuda')
    inv=D.data(np.array([pow(int(x),-1,p) for x in Z['denominators']],dtype=np.int64))
    result=np.empty((n,X.shape[1]),dtype=np.int64)
    # Keep just one column tile resident. Whole-matrix i64 conversion and
    # reduction otherwise needs several copies of a 255k-by-896 matrix.
    for j in range(0,X.shape[1],96):
        part=X[:,j:j+96]
        rep=np.int16 if p<=32768 else np.int32
        B=D.center(D.data(part.astype(rep)).to(torch.int32)).to(dtype)
        C=D.center(torch.sparse.mm(A,B)).to(torch.int64)
        result[:,j:j+96]=(C*inv[:,None]%p).cpu().numpy()
    D.mark('exact_literal_square_tiles')
    return result


def control(cache,template):
    f=template/'band-device.json'; d=load(f)
    p=d['prime'];i=d['imag']
    inp=template/f'band-mod{p}.npz';assert sh(inp)==d['output_sha256']
    g=np.load(inp); A=np.vstack((g['metric'],g['A3']))
    B=evaluate(cache,np.load(template/'operands.npz')['X'],p,i)
    assert np.array_equal(A,B)
    put(cache/'literal-square-control.json',dict(prime=p,imag=i,rows=len(B),columns=B.shape[1],
         all_entries_match=True,input_sha256=d['output_sha256'],
         operator_sha256=sh(cache/'literal-square-operator.npz')))


def fixed_source(cache,pivot,source,p,sign,out):
    from fixed_frozen_flat30_gaussian_lift import solve
    J=load(cache/'literal-square-operator.json'); P=load(pivot)
    assert J['literal_pivots_sha256']==sh(pivot)
    S=load(source.with_suffix('.json'))
    assert S['source_sha256']==sh(source) and S['prime']==p
    u=np.load(source);X=u['X']
    from hashlib import sha256
    assert sha256(u['source_keys'].astype('<u4').tobytes()).hexdigest()==J['source_coordinates_sha256']
    i=sign*next(j for j in range(1,p) if j*j%p==p-1)%p
    cols=P['pivot_columns']; E=X[:,cols]
    q=evaluate(cache,E,p,i)
    data=np.load(cache/'literal-square-operator.npz')
    b0=data['rhs'];b=(b0[:,0]+i*b0[:,1])%p
    x=solve(q,b,p)
    assert not np.any((q@x-b)%p)
    y=(E.astype(np.int64)@x)%p
    coef=np.zeros(X.shape[1],dtype=np.uint16);coef[cols]=x
    out.mkdir(parents=True,exist_ok=True)
    a=out/'fixed-vector.npz'
    np.savez_compressed(a,coefficients=coef,weighted_source=y.astype(np.uint16))
    put(out/'fixed-vector.json',dict(prime=p,imag=i,metric_rows=J['metric_rows'],A3_rows=J['A3_rows'],
        nonzero_residuals=0,characteristic_zero_claim=False,selected_literal_rows_only=True,
        common_pivots_sha256=sh(pivot),source_coordinates_sha256=J['source_coordinates_sha256'],
        basis_sha256=sh(source),matrix_sha256=J['operator_sha256'],vector_sha256=sh(a)))


def verify_conjugate(cache,pivot,source,plus,candidate):
    """Substitute the other embedding through the source and every cached pivot row."""
    import time
    import torch
    from reconstruct_frozen_flat30_gaussian import packet
    from hashlib import sha256
    t=time.monotonic()
    P=load(pivot)
    J=load(cache/'literal-square-operator.json')
    S=load(source.with_suffix('.json'))
    U=load(plus/'fixed-vector.json')
    R,v,digest=packet(candidate)
    v={k:x.astype(np.int64) for k,x in v.items()}
    p,i=U['prime'],U['imag']
    assert R['prime']==S['prime']==p and (i*i+1)%p==0
    assert J['literal_pivots_sha256']==U['common_pivots_sha256']==R['common_pivots_sha256']==sh(pivot)
    assert S['source_sha256']==U['basis_sha256']==sh(source)
    assert U['matrix_sha256']==J['operator_sha256']
    assert sh(plus/'fixed-vector.npz')==U['vector_sha256']
    with np.load(plus/'fixed-vector.npz') as f:
        for key,x in v.items():
            assert np.array_equal((x[:,0]+i*x[:,1])%p,f[key])
    ym,cm=((v[k][:,0]-i*v[k][:,1])%p for k in ('weighted_source','coefficients'))
    cols=P['pivot_columns']
    assert len(cols)*int(p-1)**2<2**53 and len(set(cols))==len(cols)
    extra=np.ones(len(cm),dtype=bool);extra[cols]=False
    assert not np.any(cm[extra])
    with np.load(source) as D:
        keys=D['source_keys']
        assert sha256(keys.astype('<u4').tobytes()).hexdigest()==J['source_coordinates_sha256']
        assert U['source_coordinates_sha256']==R['source_coordinates_sha256']==J['source_coordinates_sha256']
        X=D['X']
        assert X.shape==(len(ym),len(cm)) and X.max()<p
    def gpu(a):
        return torch.as_tensor(np.ascontiguousarray(a),device='cuda',dtype=torch.float64)
    with torch.inference_mode():
        c=gpu(cm[cols]); y=gpu(ym)
        assert X.dtype==np.dtype('uint16') and p<2**15
        B=torch.as_tensor(np.ascontiguousarray(X).view(np.int16),device='cuda')
        ids=torch.tensor(cols,device='cuda',dtype=torch.int64)
        for a in range(0,len(y),16384):
            b=min(a+16384,len(y))
            z=torch.index_select(B[a:b],1,ids).to(torch.float64)@c
            assert torch.equal(torch.remainder(z,p),y[a:b])
    values=evaluate(cache,ym[:,None],p,(-i)%p)[:,0]
    with np.load(cache/'literal-square-operator.npz') as f:
        rhs=f['rhs']
    assert np.array_equal(values,(rhs[:,0]-i*rhs[:,1])%p)
    return dict(prime=p,conjugate_imag=(-i)%p,weighted_source_coordinates=len(ym),
                exact_residual_rows=len(rhs),exact_source_transport=True,
                exact_literal_pivot_residual=True,conjugate_uniqueness_claim=False,
                independent_full_layout_claim=False,phase_is_a_theorem=False,
                source_sha256=sh(source),operator_sha256=J['operator_sha256'],
                residue_receipt_sha256=digest,wall_seconds=time.monotonic()-t)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);a=p.add_subparsers(dest='action',required=True)
    for t,fields in (('build',('prior','template','out')),('control',('cache','template'))):
        q=a.add_parser(t)
        for k in fields:q.add_argument(k,type=Path)
    v=vars(p.parse_args());globals()[v.pop('action')](**v)
