#!/usr/bin/env python3
"""Test one invariant H-1 radical packet against all three residual grade-25 sectors."""
import argparse
from collections import Counter,defaultdict
import hashlib
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock,prodchar,plus,ZERO
from check_frozen_g29_high_head import ACT,left
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart,templates
from check_frozen_null_source_high_grades import FORMS,TRANS,metric_weights,exact_weighted_support
from frozen_g25_highest_packets import Packets,Rep,exterior,tensor
from frozen_spin9_extremal import POS,hw_mults,matrices
from run_g27_cartan_stonkbot import publish
from stage_frozen_g27_cartan_augment import native,prepare
from stage_frozen_g27_compact_Cartan_blocks import dual,vector_basis
from verify_descendant_prolongation_certificate import sha


def geometry_invariant(cl,p,i):
    v,_,s,_=matrices(cl,p)
    V=Rep.from_dense(*v,[c for _,c in vector_basis(p,i)])
    R=Rep.from_dense(*s,[c for _,c in eigenspaces(cl,16,p,i)])
    V_R=tensor(V,R,p)
    R3=exterior(R,3,p)
    a=hw_mults(prodchar(Counter(V_R.w),Counter(R3.w)))
    assert a[ZERO]==1
    chart=get_chart(cl,-1)
    assert [r[1][0][:2] for r in chart]==[(v,s) for v in TRANS for s in range(16,32)]
    H=[{(v-2)*16+s:x for (v,s),x in d.items()} for d in V_R.d]
    Q=Packets.__new__(Packets)
    Q.f=Rep([ZERO],[([()],[()]) for _ in POS])
    Q.F={ZERO:[0]};Q.p=p
    Q.packets=[(0,V_R,R3)]
    W=Q.coords(ZERO)
    src=np.zeros((len(W),64),dtype=np.int32)
    inds=np.random.default_rng(491831).choice(len(W),src.shape[1],replace=False)
    src[inds,np.arange(len(inds))]=1
    proj=Q.project(ZERO,src)
    keep=next(i for i in range(proj.shape[1]) if proj[:,i].any())
    a=proj[:,keep].astype(np.int64)
    a=a*pow(int(a[np.flatnonzero(a)[0]]),-1,p)%p
    assert all((a[:,None]*proj[np.flatnonzero(a)[0]]%p==proj).flat)
    terms=[(H[h],R3.d[r],int(x)) for (_,h,r,_),x in zip(W,a,strict=True) if x]
    Vdual=Rep.from_dense(*v,[x for _,x in dual(vector_basis(p,i),p)])
    Rdual=Rep.from_dense(*s,[x for _,x in dual(eigenspaces(cl,16,p,i),p)])
    R2=exterior(Rdual,2,p)
    R2.d=[{m:x*(-1)**sum(j for j in range(16) if m>>j&1)%p for m,x in d.items()} for d in R2.d]
    return terms,Vdual,R2


def minus_rows(cl,metric,A,H,p):
    W=metric_weights(H,metric)
    exact_weighted_support(W,-1+1)
    assert not any(W[-4])
    hm={tuple(t):H.get(j,{}) for j,t in enumerate(metric['h_component_labels'])}
    h=lambda l,m:hm[l,m]
    rows={(2,x):h(*x) for x in FORMS}
    low={(4,j):axpy(dict(h(0,j)),h(1,j),-1) for j in TRANS}
    g=cl['gamma_columns'];ci=cl['C_inverse_columns']
    Y=defaultdict(dict)
    for m,r in A.items():
        if m&3 in (0,3):rows[0,m]=r
    for u,v in combinations(TRANS,2):
        q=(1<<u)|(1<<v)
        a,b=[A.get(q|k,{}) for k in (2,1)]
        D=axpy(dict(a),b,-1)
        avg=axpy(dict(a),b)
        rows[3,q]=D
        for d in range(16,32):
            t,z=ci[d]
            p0,s0=g[0][t]
            assert (p0,s0)==tuple(g[1][t])
            for j,k,sgn in ((u,v,1),(v,u,-1)):
                z1,z2=g[j][p0]
                for (src,x),c in avg.items():
                    got=left(d,x)
                    if got is not None:
                        w,s=got
                        accum(Y[1,(k,z1)],(src,w),-c*s*z*z2*s0*sgn)
    rows={k:v for k,v in {**rows,**Y}.items() if v}
    for bank in (rows,low):
        for (kind,_),item in bank.items():
            count=3-(2,2,3,1,2)[kind]
            assert all((w>>16).bit_count()==count and (w&ACT).bit_count()<=3 for _,w in item),(kind,count)
    return rows,low


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','native','baseline_stage','output_stage','manifest'):
        a.add_argument(k,type=Path)
    z=a.parse_args()
    d=z.results/'physical-dual-typed-first-local-gauge-20261119'
    mt=z.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json','metric':mt/'null-metric-clifford-fixture.json',
           'plan':mt/'strict-A3-formal-plan.bin','baseline':d/'frozen-null-g25-highest-literal-GPU.json'}
    cl,metric,baseline=(json.loads(files[k].read_bytes()) for k in ('clifford','metric','baseline'))
    plan=files['plan'].read_bytes();assert sha(files['plan'])==PLAN_SHA
    p=257; imag=16
    deficits=[q for q in baseline['blocks'] if q['joint_rank_lower_bound']<q['highest_weight_joint_target_ceiling']]
    assert len(deficits)==3 and sum(q['irrep_dimension'] for q in deficits)==256
    W=actual_fock(cl)
    F=hw_mults(Counter(W.values()))
    assert set(F)=={tuple(x['doubled_highest_weight']) for x in deficits} and all(v==1 for v in F.values())
    terms,Vlow,Rlow=geometry_invariant(cl,p,imag)
    print('normalized geometry invariant',len(terms),'coordinates',flush=True)
    Q=Packets(cl,p,imag)
    L=Packets.__new__(Packets)
    L.f=Q.f;L.F=Q.F;L.p=p;L.packets=[(4,Vlow,Rlow)]
    _,h,_,A=templates(cl,metric,plan,-1,active_only=False)
    rows,low=minus_rows(cl,metric,A,h,p)
    # Complete parent geometry order is fixed by the packet bases,
    # including rows which H-1 happens not to touch.
    geo=sorted({(k,x) for k,G,_ in Q.packets for z in G.d for x in z})
    lg=sorted(low)
    assert len(geo)==318 and len(lg)==9
    P=prepare(rows,geo,p,imag);B=prepare(low,lg,p,imag)
    z.output_stage.mkdir(parents=True,exist_ok=True)
    reports=[]
    for q in deficits:
        w=tuple(q['doubled_highest_weight'])
        f,=[f for f,t in W.items() if t==w]
        X=[(h,r,f) for h,r,c in terms]
        cs=np.asarray([c for _,_,c in terms],dtype=np.int64)
        nl=len(L.coords(w)); mm=len(Q.coords(w))
        O=native(X,B,L.projection(w,lg),nl,p,3,z.native)
        assert not (cs@O%p).any()
        packet=native(X,P,Q.projection(w,geo),mm,p,3,z.native)
        combined=(cs@packet%p).astype('<u2')
        assert combined.any()
        base='w-'+'_'.join(map(str,w))
        raw=z.baseline_stage/base/'input.bin'
        old=z.baseline_stage/base/'plan.bin'
        assert sha(raw)==q['input_sha256'] and sha(old)==q['plan_sha256']
        M=np.fromfile(raw,dtype='<u2').reshape(mm,q['sampled_source_count'])
        P3=np.column_stack((M,combined))
        out=z.output_stage/base;out.mkdir(exist_ok=True)
        P3.tofile(out/'input.bin')
        wire=bytearray(old.read_bytes())
        assert wire[:8]==b'FKHWCS01' and struct.unpack_from('<2I',wire,8)==M.shape
        struct.pack_into('<I',wire,12,P3.shape[1])
        (out/'plan.bin').write_bytes(wire)
        rec={k:v for k,v in q.items() if k not in ('GPU_projector','GPU_rank','projected_u16_sha256',
                  'joint_rank_lower_bound','rank_omitting_U','actual_U_conditioned_rank_lower_bound',
                  'all_simple_raising_residuals_verified')}
        rec.update(sampled_source_count=P3.shape[1],input_sha256=sha(out/'input.bin'),plan_sha256=sha(out/'plan.bin'),
                   added_Hminus1_columns=1,added_column_sha256=hashlib.sha256(combined).hexdigest(),
                   n_transverse_metric_rows_verified_zero=nl,Fock_highest_state=f,
                   Hminus1_invariant_geometry_terms=len(terms))
        reports.append(rec)
        publish(z.manifest,{'schema':'11d-frozen-grade25-Hminus1-invariant-stage-v1','prime':p,
                            'inputs':{k:sha(v) for k,v in files.items()},'blocks':reports})
        print(w,P3.shape,'one new invariant column, zero transverse-null metric',flush=True)


if __name__=='__main__':
    main()
