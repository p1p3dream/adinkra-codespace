#!/usr/bin/env python3
"""Stage and seal exact generic Artinian origin-field witnesses for the corrected line."""

import argparse
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations
import json
from pathlib import Path
import struct

import numpy as np

N=11
P=257
PAIRS=list(combinations(range(N),2))
SYMS=list(combinations_with_replacement(range(N),2))
TRIPLES=list(combinations(range(N),3))
CUBIC=list(combinations_with_replacement(range(N),3))
SIG=np.array([-1,*([1]*10)],dtype=np.int64)


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def tensor():
    r=np.random.default_rng(72491)
    v=r.integers(-3,4,size=len(CUBIC),dtype=np.int64)
    C=np.zeros((N,N,N),dtype=np.int64)
    for key,c in zip(CUBIC,v,strict=True):
        for z in set(permutations(key)):
            C[z]=c
    return C,[int(c) for c in v]


def coo(path, cols, nrow):
    buf=[]
    for c,v in enumerate(cols):
        buf.extend(((c*nrow+r)<<16)|(x%P) for r,x in sorted(v.items()) if x%P)
    arr=np.array(buf,dtype='<u8')
    path.write_bytes(struct.pack('<8sQ',b'FKRCOO01',len(buf))+arr.tobytes())
    return dict(rows=nrow,columns=len(cols),nonzero_cells=len(buf),sha256=sha(path))


def form_maps(C,trace):
    bidx={k:i for i,k in enumerate(TRIPLES)}
    F=np.zeros((N*165,N*55),dtype=np.int64)
    chain=np.zeros((N*55,N),dtype=np.int64)
    for a,(j,k) in enumerate(PAIRS):
        chain[55*j+a,k]=1
        chain[55*k+a,j]=-1
        for i in range(N):
            if i in (j,k):continue
            b=bidx[tuple(sorted((i,j,k)))]
            F[b::165,a::55]+=(-1)**(int(i>j)+int(i>k))*C[:,i,:]
    assert not np.any(F@chain) and np.count_nonzero(chain)==110
    assert all(np.count_nonzero(chain[:,j])==10 for j in range(N))
    assert np.max(np.count_nonzero(chain,axis=1))==1
    A=(trace[:,None,None]*np.eye(165,dtype=np.int64)[None,:,:]).reshape(N*165,165)
    G=np.zeros((330,165),dtype=np.int64)
    four={k:i for i,k in enumerate(combinations(range(N),4))}
    for j,L in enumerate(TRIPLES):
        for i in range(N):
            if i not in L:G[four[tuple(sorted((i,*L)))],j]=int(trace[i])*(-1)**sum(i>k for k in L)
    # The cubic ordinary curl of qB computed directly through p times
    # the dual quadric v_i is multiplication by the nonzero trace covector.
    assert np.any(G)
    return F,np.column_stack((F,A)),G


def cols(mat):
    return [{int(i):int(v[i]) for i in np.flatnonzero(v)} for v in mat.T]


def metric(C,gamma):
    ix={s:i for i,s in enumerate(SYMS)}
    pack=lambda a,b,s:32*(N*a+b)+s
    n=N*N*32
    B=[{} for _ in range(2*n)]
    row=lambda k,a,b,s:(66*k+ix[tuple(sorted((a,b)))])*32+s
    for k in range(N):
        for b in range(N):
            for s in range(32):
                q=B[pack(k,b,s)]
                for a in range(N):
                    t,c=gamma[a][s]
                    q[row(k,a,b,t)]=int(SIG[a])*c*(1+(a==b))
                q=B[n+pack(k,b,s)]
                for a in range(N):
                    for l in range(N):
                        v=int(C[l,a,k])*(1+(a==b))
                        if v:q[row(l,a,b,s)]=-v
    # Independently apply the compiled matrix bytes to each literal
    # gradient pair (psi=p epsilon, Y=Gamma epsilon), before reduction.
    for j in range(N):
        for s in range(32):
            residue={}
            def accumulate(v,c):
                for r,x in v.items():
                    z=residue.get(r,0)+c*x
                    if z:residue[r]=z
                    elif r in residue:del residue[r]
            for a in range(N):
                for k in range(N):
                    c=int(C[k,a,j])
                    if c:accumulate(B[pack(k,a,s)],c)
                t,c=gamma[a][s]
                accumulate(B[n+pack(j,a,t)],int(SIG[a])*c)
            assert not residue
    # The Y leg is independently injective on all 352 gradient pairs.
    assert sorted(t for t,c in gamma[0])==list(range(32))
    assert all(c in (-1,1) for t,c in gamma[0])
    return B


def stage(gamma_file,old_case,old_pR,root):
    root.mkdir(parents=True,exist_ok=True)
    C,v=tensor()
    trace=np.einsum('kii,i->k',C,SIG)
    assert np.any(trace)
    F,J,G=form_maps(C,trace)
    a=metric(C,json.loads(gamma_file.read_text())['gamma_columns'])
    cases={}
    for label,mat in (('catalecticant',C.reshape(N,-1)),('form_gauge',F),('form_and_q',J),('flux',G)):
        cases[label]=coo(root/(label+'.coo'),cols(mat),len(mat))
    cases['uncurled_metric']=coo(root/'uncurled_metric.coo',a,N*66*32)
    prior=json.loads(old_case.read_text())
    assert prior['corrected_family']['top_3form_constant_coefficient_image_rank']==165
    R=json.loads(old_pR.read_text())
    assert R['first_momentum_rarita_obstruction_dimension_killed']==320 and R['sector_count']==32
    out=dict(schema='11d-generic-cubic-origin-field-stage-v1',prime=P,
             polynomial_base_hilbert_function=[1,11,11,1],
             cubic_tensor_on_sorted_index_triples=v,trace_covector=[int(x) for x in trace],
             input_sha256=dict(clifford=sha(gamma_file),old_nonuniform_image=sha(old_case),previous_rarita=sha(old_pR)),
             independent_metric_gradient_pairs_checked=352,independent_gauge_for_gauge_columns_checked=11,
             shapes=cases)
    (root/'manifest.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    for k,v in cases.items():print(k,v,flush=True)


def seal(stage_path,report,output):
    s=json.loads(stage_path.read_text())
    d=json.loads(report.read_text())
    assert s['prime']==P and d['prime']==P
    assert d['stage_sha256']==sha(stage_path)
    assert s['independent_metric_gradient_pairs_checked']==352
    assert s['independent_gauge_for_gauge_columns_checked']==11
    ranks=dict(catalecticant=11,form_gauge=594,form_and_q=759,flux=120,uncurled_metric=7392)
    assert set(d['cases'])==set(s['shapes'])==set(ranks)
    for k,rank in ranks.items():
        target=s['shapes'][k]
        a=d['cases'][k]
        assert a['input_sha256']==target['sha256']
        assert (a['rank'],a['rows'],a['columns'],a['prime'])==(rank,target['rows'],target['columns'],P)
    assert ranks['form_and_q']==ranks['form_gauge']+165
    data=dict(schema='11d-corrected-line-generic-cubic-origin-field-image-v1',
              stage_sha256=sha(stage_path),device_rank_sha256=sha(report),
              ranks_on_explicit_cubic_tensor=ranks,
              exact_generic_metric_curvature_image=0,exact_generic_Rarita_curvature_image=0,
              exact_generic_four_form_curvature_image=120,
              exact_generic_potential_class_image_with_uncurled_A3=165,
              exact_generic_curvature_flat_non_gauge_A3_classes=45,
              scope='Nonempty Zariski-open class of nondegenerate graded length-24 central cubic quotients. Actual fixed corrected line with canonical metric compensation and coupled equations. Not arbitrary nonuniform modules or off-shell gauge lifting.')
    output.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps(data),flush=True)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    sub=a.add_subparsers(dest='mode',required=True)
    m=sub.add_parser('stage')
    for k in ('gamma','old_case','old_pR','out'):m.add_argument(k,type=Path)
    p=sub.add_parser('seal')
    for k in ('manifest','report','out'):p.add_argument(k,type=Path)
    z=a.parse_args()
    if z.mode=='stage':stage(z.gamma,z.old_case,z.old_pR,z.out)
    else:seal(z.manifest,z.report,z.out)


if __name__=='__main__':
    main()
