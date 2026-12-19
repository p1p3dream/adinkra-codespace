#!/usr/bin/env python3
"""Add lower-frame columns to a literal grade-23 highest-weight solve at fixed n-perp metric."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock,plus
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates,get_chart
from check_frozen_null_source_high_grades import TRANS
from frozen_g25_highest_packets import Packets,Rep
from frozen_spin9_extremal import matrices
from run_g27_cartan_stonkbot import publish
from stage_frozen_g25_minus1_invariant import minus_rows
from stage_frozen_g27_cartan_augment import native,prepare,source_cols
from stage_frozen_g27_compact_Cartan_blocks import dual,vector_basis
from verify_descendant_prolongation_certificate import sha


def low_source_coordinates(cl,p,imag):
    basis=vector_basis(p,imag)
    spin=eigenspaces(cl,16,p,imag)
    chart=get_chart(cl,-1)
    assert [r[1][0][:2] for r in chart]==[(v,s) for v in TRANS for s in range(16,32)]
    return [(plus(w,u),{(a-2)*16+s:x*y%p for a,x in v.items() for s,y in h.items()})
            for w,v in basis for u,h in spin]


def inverse(X,p):
    m,n=X.shape
    assert m==n
    a=np.concatenate((X,np.eye(m,dtype=np.int32)),axis=1).astype(np.int64)
    for j in range(m):
        piv=np.flatnonzero(a[j:,j])
        assert len(piv),(m,j)
        i=int(piv[0])+j
        if i!=j:a[[j,i]]=a[[i,j]]
        a[j]=a[j]*pow(int(a[j,j]),-1,p)%p
        v=a[:,j].copy();v[j]=0
        a=(a-v[:,None]*a[j])%p
    assert np.array_equal(a[:,:m],np.eye(m,dtype=np.int32))
    return a[:,m:].copy()


def exact_mod_matrix_product(a,b,p):
    # Multiplicands are small nonnegative residues. BLAS double
    # accumulation is exact by the same per-dot integer bound.
    assert a.shape[1]==b.shape[0] and a.shape[1]*(p-1)**2<2**53
    return (a.astype(np.float64)@b.astype(np.float64)).astype(np.int64)%p


def native_conditioned(X,selected,W,Qproj,L,LG,G,B,P,m,w,p,library,piv):
    # Group by the input active Fock state because the n-transverse
    # metric has one radical and no active Clifford derivative.
    opts=defaultdict(list); groups=defaultdict(list)
    for j,(_,_,f) in enumerate(X):groups[f].append(j)
    for j in selected:opts[X[j][-1]].append(j)
    outcome=[];packed=[]
    exact_metric_rows=0; max_metric_size=0
    for f,samples in opts.items():
        L.F={W[f]:[f]}
        L.coords.cache_clear()
        d=len(L.coords(w))
        if not d:
            Z=native([X[j] for j in samples],P,Qproj,m,p,4,library)
            outcome.append(Z)
            continue
        ids=groups[f]
        assert all(X[j][-1]==f for j in ids)
        P_low=L.projection(w,LG)
        R=native([X[j] for j in ids],B,P_low,d,p,4,library)
        aux=np.empty(d,dtype=np.int64)
        assert piv(R.ctypes.data,*R.shape,p,aux.ctypes.data)==d,(w,f,d,len(ids))
        exact_metric_rows+=d;max_metric_size=max(max_metric_size,d)
        # The pivots are positions in `ids`, not global columns.
        anchors=[ids[j] for j in aux]
        inv=inverse(R[aux].T,p)
        pos={j:i for i,j in enumerate(ids)}
        sampled=R[[pos[j] for j in samples]].T
        Y=exact_mod_matrix_product(inv,sampled,p)
        assert np.array_equal(exact_mod_matrix_product(R[aux].T,Y,p),sampled)
        Z=native([X[j] for j in anchors+samples],P,Qproj,m,p,4,library)
        # Avoid a large temporary double matrix for the full target.
        result=np.empty((len(samples),m),dtype='<u2')
        for k in range(0,m,2048):
            sl=slice(k,min(m,k+2048))
            corr=exact_mod_matrix_product(Y.T,Z[:d,sl],p)
            result[:,sl]=(Z[d:,sl].astype(np.int64)-corr)%p
        outcome.append(result)
        packed.append({'fock':f,'rank':d,'source_sample_count':len(samples),
                       'pivot_columns_sha256':hashlib.sha256(np.asarray(anchors,dtype='<u4').tobytes()).hexdigest()})
    return np.concatenate(outcome,axis=0).T.copy(order='C'),packed,exact_metric_rows,max_metric_size


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','native','flint_pivots','baseline_stage','staged','manifest'):
        a.add_argument(k,type=Path)
    a.add_argument('--weight',nargs=4,type=int,action='append')
    a.add_argument('--columns',type=int,default=768)
    a.add_argument('--baseline',type=Path)
    z=a.parse_args()
    d=z.results/'physical-dual-typed-first-local-gauge-20261119'
    mt=z.results/'physical-fk-pure-primitive-source-20261119'
    f={'clifford':mt/'null-clifford-section-complete-fixture.json','metric':mt/'null-metric-clifford-fixture.json',
       'A3_plan':mt/'strict-A3-formal-plan.bin',
       'baseline':z.baseline or d/'frozen-null-g23-highest-literal-GPU-tail.json'}
    cl,metric,old=(json.loads(f[x].read_bytes()) for x in ('clifford','metric','baseline'))
    plan=f['A3_plan'].read_bytes();assert sha(f['A3_plan'])==PLAN_SHA
    p=257; i=16
    items=[q for q in old['blocks'] if q['joint_rank_lower_bound']<q['highest_weight_joint_target_ceiling']]
    if z.weight:items=[q for q in items if q['doubled_highest_weight'] in z.weight]
    if not items:
        print('no currently verified deficient sectors to augment',flush=True)
        return
    W=actual_fock(cl);H=low_source_coordinates(cl,p,i);R=eigenspaces(cl,16,p,i)
    Q=Packets(cl,p,i,23)
    v,_,_,_=matrices(cl,p)
    VV=Rep.from_dense(*v,[x for _,x in dual(vector_basis(p,i),p)])
    L=Packets.__new__(Packets)
    L.f=Q.f;L.p=p;L.shift=1;L.packets=[(4,VV,Q.packets[0][2])]
    _,m,_,A=templates(cl,metric,plan,-1,active_only=False)
    rows,low=minus_rows(cl,metric,A,m,p)
    G=sorted({(k,x) for k,V,_ in Q.packets for vv in V.d for x in vv})
    LG=sorted(low)
    assert len(G)==318 and len(LG)==9
    P=prepare(rows,G,p,i);B=prepare(low,LG,p,i)
    piv=CDLL(str(z.flint_pivots)).frozen_g27_metric_pivots
    piv.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p];piv.restype=c_long
    z.staged.mkdir(parents=True,exist_ok=True)
    result=[]
    for q in items:
        w=tuple(q['doubled_highest_weight']); n=tuple(w)
        X=source_cols(w,W,H,R,p,4)
        selected=sorted(np.random.default_rng(871227).choice(len(X),min(len(X),z.columns),replace=False).tolist())
        mm=len(Q.coords(w));proj=Q.projection(w,G)
        Z,records,rows,max_d=native_conditioned(X,selected,W,proj,L,LG,G,B,P,mm,w,p,z.native,piv)
        assert Z.shape==(mm,len(selected))
        nm='w-'+'_'.join(map(str,n))
        seed=z.baseline_stage/nm
        assert sha(seed/'input.bin')==q['input_sha256'] and sha(seed/'plan.bin')==q['plan_sha256']
        A=np.fromfile(seed/'input.bin',dtype='<u2').reshape(mm,q['sampled_source_count'])
        M=np.column_stack((A,Z))
        write=z.staged/nm;write.mkdir(exist_ok=True)
        M.tofile(write/'input.bin')
        buf=bytearray((seed/'plan.bin').read_bytes())
        assert buf[:8]==b'FKHWCS01' and struct.unpack_from('<2I',buf,8)==A.shape
        struct.pack_into('<I',buf,12,M.shape[1])
        (write/'plan.bin').write_bytes(buf)
        rec={k:v for k,v in q.items() if k not in ('GPU_projector','GPU_rank','projected_u16_sha256',
                  'joint_rank_lower_bound','rank_omitting_U','actual_U_conditioned_rank_lower_bound',
                  'all_simple_raising_residuals_verified')}
        rec.update(sampled_source_count=M.shape[1],input_sha256=sha(write/'input.bin'),
                   plan_sha256=sha(write/'plan.bin'),added_Hminus1_columns=Z.shape[1],
                   literal_nT_annihilator_verified=True,exact_nT_rows_checked_over_Fock_blocks=rows,
                   max_nT_rows_per_one_Fock_metric_pivot=max_d,metric_pivot_replays=records)
        result.append(rec)
        publish(z.manifest,{'schema':'11d-frozen-grade23-Hminus1-conditioned-stage-v1','prime':p,'source_grade':23,
                 'inputs':{**{k:sha(x) for k,x in f.items()},'capacity':old['inputs']['capacity']},'blocks':result})
        print(w,M.shape,'nT rows',rows,'max local pivot',max_d,flush=True)


if __name__=='__main__':
    main()
