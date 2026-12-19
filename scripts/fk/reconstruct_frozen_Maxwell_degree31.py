#!/usr/bin/env python3
"""Recover exact Gaussian coefficients and solve the first coupled Maxwell band."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import lcm,prod
from pathlib import Path

import numpy as np

from solve_frozen_Maxwell_global_metric_bands import gmul,gsub,gdiv,nonzero
from transport_frozen_Maxwell_receivers import digest

Z=(0,0)


def read_devices(root,stage,ps):
    ix=set()
    files={}
    for p in ps:
        for s in ('plus','minus'):
            dr=root/(str(p)+'-'+s)
            f=dr/'degree31-residues.npz'
            d=json.loads((dr/'device.json').read_text())
            assert d['residues_sha256']==digest(f) and d['prime']==p
            assert d['input_stage_sha256']==digest(stage/'manifest.json')
            assert d['independent_old_witness_top_components']==8
            assert d['arithmetic_integer_bound']<2**24
            with np.load(f) as a:
                ix.update(map(int,a['indices']))
            files[p,s]=f,d
    return np.array(sorted(ix),dtype=np.int64),files


def lift_residue(f,idx,p):
    with np.load(f) as A:
        Y=np.zeros((len(idx),71),dtype=np.int64)
        Y[np.searchsorted(idx,A['indices'])]=A['values']
        return Y%p,A['A3_top'].astype(np.int64)%p


def crt(root,stage,bounds):
    ps=bounds['primes']
    idx,files=read_devices(root,stage,ps)
    a,b=(np.zeros((len(idx),71),dtype=np.int64) for _ in range(2))
    c,e=(np.zeros((165,71),dtype=np.int64) for _ in range(2))
    M=1
    DA=bounds['A3_common_denominator']
    DD=bounds['descendant_common_denominator_without_primitive_scale']
    for p in ps:
        (f,dr),(g,ds)=files[p,'plus'],files[p,'minus']
        i=dr['i_residue']
        assert (i+ds['i_residue'])%p==0 and i*i%p==p-1
        v,w=lift_residue(f,idx,p)
        x,y=lift_residue(g,idx,p)
        a0=(v+x)*(pow(2,-1,p)*(DD%p)%p)%p
        b0=(v-x)*(pow(2*i,-1,p)*(DD%p)%p)%p
        c0=(w+y)*(pow(2,-1,p)*(DA%p)%p)%p
        e0=(w-y)*(pow(2*i,-1,p)*(DA%p)%p)%p
        def put(val,res):
            if M*p>=2**62 and val.dtype!=object:
                val=val.astype(object)
            k=(res-(val%p))*pow(M,-1,p)%p
            return val+M*k
        a,b,c,e=(put(v,w) for v,w in ((a,a0),(b,b0),(c,c0),(e,e0)))
        M*=p
        print('CRT',p,M.bit_length(),flush=True)
    assert M==prod(ps)==int(bounds['prime_product'])
    assert M>2*int(bounds['descendant_numerator_abs_bound'])
    a,b,c,e=(np.where(r>M//2,r-M,r) for r in (a,b,c,e))
    assert max(np.abs(a).max(),np.abs(b).max())<=int(bounds['descendant_numerator_abs_bound'])
    bound=int(bounds['A3_numerator_abs_bounds_by_word'][0])
    assert max(np.abs(c).max(),np.abs(e).max())<=bound
    return idx,a,b,c,e,files


def modvec(row,p=257,i=16):
    return [(int(a)%p+i*(int(b)%p))%p for a,b in row]


def independent(mat,limit=None,p=257):
    piv={}
    rr=[]
    for j,x in enumerate(mat):
        a=np.array(x,dtype=np.int64)%p
        for k,v in sorted(piv.items()):
            if a[k]:
                a=(a-int(a[k])*v)%p
        pos=np.flatnonzero(a)
        if not len(pos):
            continue
        k=int(pos[0])
        piv[k]=a*pow(int(a[k]),-1,p)%p
        rr.append(j)
        if limit and len(rr)==limit:
            break
    return rr,sorted(piv)


def gaussian_solve(sq,b):
    n=len(sq)
    M=[[tuple(map(Q,v)) for v in a]+[tuple(map(Q,c))] for a,c in zip(sq,b,strict=True)]
    for j in range(n):
        u=next(k for k in range(j,n) if nonzero(M[k][j]))
        M[u],M[j]=M[j],M[u]
        b=M[j][j]
        M[j]=[gdiv(x,b) for x in M[j]]
        for k in range(n):
            if k!=j and nonzero(M[k][j]):
                c=M[k][j]
                M[k]=[gsub(x,gmul(c,y)) for x,y in zip(M[k],M[j],strict=True)]
    return [v[-1] for v in M]


def basis_certificate(rr,ii,rank):
    rows,cols=independent(((a%257+16*(b%257))%257 for a,b in zip(rr,ii,strict=True)),rank)
    assert len(rows)==len(cols)==rank
    C=[[(rr[r,j],ii[r,j]) for j in cols] for r in rows]
    a,b=rr[:,cols],ii[:,cols]
    coeff=[]
    for k in range(rr.shape[1]):
        x=gaussian_solve(C,[(rr[r,k],ii[r,k]) for r in rows])
        m=lcm(*(y.denominator for q in x for y in q))
        xr=np.asarray([int(u*m) for u,_ in x],dtype=object)
        xi=np.asarray([int(v*m) for _,v in x],dtype=object)
        assert np.array_equal(a@xr-b@xi,rr[:,k]*m),k
        assert np.array_equal(a@xi+b@xr,ii[:,k]*m),k
        coeff.append([[str(u),str(v)] for u,v in x])
    return rows,cols,coeff


def metric_rows(a,b):
    for f,k in ((a,'exact_scaled_word_rows'),(b,'exact_nonzero_rows')):
        for z in json.loads(f.read_text())[k]:
            r=[Z]*71
            for j,x in z[-1].items():
                r[int(j)]=tuple(x)
            yield r


def evaluate(row,x):
    z=Z
    for j,t in x.items():
        a,b=gmul(row[j],t)
        z=z[0]+a,z[1]+b
    return z


def numbers(vec):
    return [[j,str(a),str(b)] for j,(a,b) in sorted(vec.items()) if a or b]


def run(fields,stage,capacity,met28,upper,out):
    bounds=json.loads(capacity.read_text())
    idx,r,i,a,b,files=crt(fields,stage,bounds)
    print('exact reconstructed rows',len(idx),flush=True)
    rr,cc,coeff=basis_certificate(r,i,4)
    matter=[list(zip(r[k],i[k],strict=True)) for k in rr]
    print('exact matter rank 4',flush=True)
    met=list(metric_rows(met28,upper))
    mr,_=independent(map(modvec,met),9)
    assert len(mr)==9
    base=matter+[met[j] for j in mr]
    assert len(independent(map(modvec,base))[0])==13
    nf=list(combinations(range(11),3)).index((1,3,5))
    top_row=list(zip(a[nf],b[nf],strict=True))
    DA=bounds['A3_common_denominator']
    joint=base+[top_row]
    _,jj=independent(map(modvec,joint))
    assert len(jj)==14
    old={1:(18,0),2:(1,0)}
    assert evaluate(top_row,old)==(53760*DA,0)
    fixrhs=[tuple(-a for a in evaluate(q,old)) for q in base]
    left=[row[18:] for row in base]
    rj,cj=independent(map(modvec,left))
    fixed_possible=False
    sol={}
    if rj:
        test=gaussian_solve([[left[s][j] for j in cj] for s in rj],[fixrhs[s] for s in rj])
        y={18+j:q for j,q in zip(cj,test,strict=True)}
        sol=old|y
        fixed_possible=all(evaluate(row,sol)==Z for row in base)
    if fixed_possible:
        sol={k:gdiv(x,(-26880,0)) for k,x in sol.items()}
    else:
        test=gaussian_solve([[row[j] for j in jj] for row in joint],[Z]*13+[(-2*DA,0)])
        sol=dict(zip(jj,test,strict=True))
    assert all(evaluate(row,sol)==Z for row in base)
    assert evaluate(top_row,sol)==(-2*DA,0)
    # The old witness had no metric curvature. Verify exactly how often its
    # first coupled matter band fails before the new correction.
    vr=18*r[:,1]+r[:,2]; vi=18*i[:,1]+i[:,2]
    old_bad=np.flatnonzero((vr!=0)|(vi!=0))
    assert len(old_bad)
    first=int(old_bad[0])
    out.mkdir(parents=True,exist_ok=True)
    note=dict(schema='11d-frozen-Maxwell-coupled-first-descendant-exact-v1',
        inputs=dict(stage=digest(stage/'manifest.json'),capacity=digest(capacity),
                   metric_R28=digest(met28),upper_metric=digest(upper)),
        field_inputs={str(p)+'-'+s:digest(f) for (p,s),(f,_) in files.items()},
        CRT_exact_nonzero_row_count=len(idx),exact_descendant_rank=4,
        exact_joint_metric_descendant_rank=13,exact_rank_with_normalization=14,
        affine_dimension_in_71_inputs=57,
        descendant_selected_rows=[int(idx[k]) for k in rr],descendant_selected_columns=cc,
        descendant_row_span_coefficients_in_selected_columns=coeff,
        checked_gaussian_row_span_cells=int(r.size),
        normalization_value='-2',normalized_witness_in_integer_source_frame=numbers(sol),
        normalized_witness_keeps_old_upper_input_proportions=fixed_possible,
        old_witness_nonzero_exact_descendant_rows=len(old_bad),
        old_witness_first_exact_descendant_numerator=[int(idx[first]),str(vr[first]),str(vi[first])],
        scope=('Full exact metric bands 32/30/28, normalized G32 and entire degree31 '
               'unchanged matter descendant hold for the witness. Lower descendants, '
               'Euler and remaining coupled selected equations are not claimed.'))
    (out/'exact-first-descendant.json').write_text(json.dumps(note,indent=2,sort_keys=True)+'\n')
    print('exact joint rank 13, normalized affine dimension 57, fixed upper',fixed_possible,
          'old failed rows',len(old_bad),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fields','stage','capacity','metric_R28','upper_metric','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fields,a.stage,a.capacity,a.metric_R28,a.upper_metric,a.out)
