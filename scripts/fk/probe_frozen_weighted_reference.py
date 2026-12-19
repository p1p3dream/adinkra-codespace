#!/usr/bin/env python3
"""Literal precursor at t=1 in a small, complete weighted Spin(9) block."""

import argparse
from ctypes import CDLL
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock
from check_frozen_grade15_first_normal_tile import evaluate, flatten, matter_variation, native_matrix, rank
from check_frozen_null_socle_source_preimage import PLAN_SHA, templates
from frozen_spin9_extremal import POS,SIM
from stage_frozen_g27_cartan_augment import H1_coords
from stage_frozen_literal_highest import LiteralPackets, SourceSampler, literal_rows, low_source_coordinates
from stage_frozen_spin9_cuda_plan import write_plan
from verify_descendant_prolongation_certificate import sha


def project_device(Q,w,A,where,host,remote,program):
    """Project one whole receiving grade in a single exact CUDA invocation."""
    assert Q.p==257 and A.size
    where.mkdir(parents=True,exist_ok=True)
    f=where/'input.bin';z=where/'plan.bin';dest=where/'projected.bin'
    m,n=A.shape
    A.astype('<u2').tofile(f)
    graph=write_plan(Q,w,m,n,z)
    shell=lambda cmd:subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=8',host,cmd],
                                             text=True,timeout=300)
    r=shell(f'mktemp -d {shlex.quote(remote+"/weighted-row.XXXXXXXX")}').strip()
    # A failed run leaves the private replay directory for inspection.
    subprocess.run(['scp','-q',str(f),str(z),f'{host}:{r}/'],check=True,timeout=300)
    cmd=(f'cd {shlex.quote(r)} && sha256sum input.bin plan.bin && '
         f'{shlex.quote(program)} plan.bin input.bin projected.bin && sha256sum projected.bin')
    deadline=time.monotonic()+900
    while int(shell('nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits').strip())<2048:
        if time.monotonic()>=deadline:raise TimeoutError('Waiting for an exact projector memory window')
        time.sleep(10)
    raw=shell(cmd).splitlines()
    assert len(raw)==4
    assert [h.split()[0] for h in raw[:2]]==[sha(f),sha(z)]
    stats=json.loads(raw[2])
    assert (stats['rows'],stats['columns'],stats['graphs'],stats['simple_raising_residual'])==(m,n,graph,0)
    subprocess.run(['scp','-q',f'{host}:{r}/projected.bin',str(dest)],check=True,timeout=300)
    assert sha(dest)==raw[3].split()[0]
    P=np.fromfile(dest,dtype='<u2').reshape(m,n)
    controls=sorted({0,n//2,n-1})
    assert np.array_equal(Q.project(w,A[:,controls]),P[:,controls])
    record=dict(input_sha256=sha(f),plan_sha256=sha(z),projected_sha256=sha(dest),
                verified_CPU_columns=controls,device=stats)
    (where/'receipt.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    return P.astype(np.int64),record


def stage(root,native,out,weight,grades,prime,calibrate,bank_cache=None,Q_cache=None,
          sample_per_boost=0,cell_budget=10000000,remote_device=None,fast_radical_cache=None,
          check_literal=False):
    p=prime
    I=next(i for i in range(1,p) if i*i%p==p-1)
    w=tuple(weight)
    grades=sorted(set(grades),reverse=True)
    assert all(g in range(5,26,2) for g in grades)
    assert all((g-grades[0])%4==0 for g in grades)
    a=root/'physical-fk-pure-primitive-source-20261119'
    paths=dict(clifford=a/'null-clifford-section-complete-fixture.json',
               metric=a/'null-metric-clifford-fixture.json',A3=a/'strict-A3-formal-plan.bin')
    assert sha(paths['A3'])==PLAN_SHA
    cl,m=(json.loads(paths[k].read_text()) for k in ('clifford','metric'))
    wire=paths['A3'].read_bytes()
    G=np.zeros((11,32,32),dtype=np.int64)
    C=np.zeros((32,32),dtype=np.int64)
    for a,R in enumerate(cl['gamma_columns']):
        for j,(i,c) in enumerate(R):G[a,i,j]=c
    for j,(i,c) in enumerate(cl['C_inverse_columns']):C[i,j]=-c
    assert np.array_equal(C@G[0],np.eye(32,dtype=np.int64))
    fock=actual_fock(cl)
    H,R=(eigenspaces(cl,k,p,I) for k in (0,16))
    fields=(R,low_source_coordinates(cl,p,I),H1_coords(cl,H,p,I),H)
    if Q_cache is None:Q_cache={}
    Q={}
    for g in grades:
        if g not in Q_cache:Q_cache[g]=LiteralPackets(cl,p,I,(25-g)//2,fast_radical_cache)
        Q[g]=Q_cache[g]
    samples={}; widths={}; full_widths={}; audits={}; heights={}
    for g,q in Q.items():
        audits[g]=q.sparse_projection(w)
        heights[g]=len(q.coords(w))
        widths[g]=[]
        full_widths[g]=[]
        x={}
        rng=np.random.default_rng(22162026)
        for d,B,F in zip(range(2+q.shift,6+q.shift),(-3,-1,1,3),fields,strict=True):
            S=SourceSampler(fock,F,R,p,d)
            n=S.count(w)
            full_widths[g].append(n)
            k=min(n,sample_per_boost) if sample_per_boost else n
            widths[g].append(k)
            if k:
                chosen=sorted(rng.choice(n,k,replace=False)) if k<n else list(range(n))
                x[B]=S.sample(w,chosen,n)
        samples[g]=x
    assert sum(map(sum,widths.values()))*sum(heights.values())<cell_budget,(w,widths,heights)
    out.mkdir(parents=True,exist_ok=True)
    lib=CDLL(str(native))
    bank={} if bank_cache is None else bank_cache
    axes={tuple(x):i for i,x in enumerate(m['h_component_labels'])}
    for b in sorted(set().union(*map(set,samples.values()))):
        if b in bank:continue
        _,h,_,A=templates(cl,m,wire,b,active_only=False,
                          fast_three_actions=fast_radical_cache is not None)
        D=matter_variation(cl,wire,b)
        for k,x in D.items():
            if k in A:axpy(A[k],x)
            else:A[k]=dict(x)
        t=literal_rows(A,h,m['h_component_labels'],p,None,0)
        # At t=1 the normal annihilator in the two-plane is (0,-2).
        for k in range(2,11):
            t[4,k]={u:-2*v for u,v in h.get(axes[1,k],{}).items()}
        t[5,0]={u:4*v for u,v in h.get(axes[1,1],{}).items()}
        bank[b]=flatten(t)
        print('reference compiler frame boost',b,flush=True)
    raw={}; M={}; device={}; literal_checks=[]
    for g in grades:
        geom={(k,v) for k,v,_,_ in audits[g]} if check_literal else None
        checkbank={}
        for h in grades:
            a=[]
            if heights[g]:
                for B,S in sorted(samples[h].items()):
                    R=native_matrix(S,bank[B],audits[g],heights[g],p,I,4,lib)
                    if check_literal and g<=h:
                        if B not in checkbank:
                            checkbank[B]={j:[t for t in u if t[:2] in geom] for j,u in bank[B].items()}
                        for col in sorted({0,len(S)//2,len(S)-1}):
                            actual={int(k):int(R[k,col]) for k in np.flatnonzero(R[:,col])}
                            assert actual==evaluate(S[col],checkbank[B],audits[g],p,I,4),(g,h,B,col)
                            literal_checks.append([g,h,B,col])
                    a.append(R)
            raw[g,h]=np.concatenate(a,axis=1) if a else np.zeros((heights[g],sum(widths[h])),dtype=np.int64)
            if g>h:assert not raw[g,h].any(),(w,g,h)
        A=np.concatenate([raw[g,h] for h in grades],axis=1)
        if remote_device and A.size:
            P,device[g]=project_device(Q[g],w,A,out/f'gpu-row-{g}',*remote_device)
        else:
            P=Q[g].project(w,A)
        offset=0
        for h in grades:
            V=P[:,offset:offset+sum(widths[h])]
            offset+=sum(widths[h])
            for k in SIM:
                if not remote_device or not A.size:
                    _,res=Q[g].take_step(w,V,POS.index(k),0)
                    assert not res.any()
            M[g,h]=V
        assert offset==P.shape[1]
    if calibrate:
        assert p==257 and grades==[19,15] and w==(12,0,0,0) and not sample_per_boost
        ref=np.load(calibrate)
        for tag,k in (('raw15',(15,15)),('raw19',(19,19)),('normal19to15',(15,19))):
            assert np.array_equal(ref[tag],raw[k]),(tag,k)
    lo={}
    for th in grades:
        for inh in grades:
            block=np.block([[M[g,h] for h in grades if h<=inh] for g in grades if g>=th])
            lo[f'{th},{inh}']=rank(block,p)
    np.savez_compressed(out/'blocks.npz',**{f'raw_{g}_{h}':x for (g,h),x in raw.items()},
                        **{f'projected_{g}_{h}':x for (g,h),x in M.items()})
    j=dict(schema='11d-frozen-literal-weighted-reference-v1',prime=p,doubled_weight=w,
           target_rows_by_grade=heights,source_columns_by_grade_and_boost=widths,
           source_candidates_by_grade_and_boost=full_widths,
           exact_device_projections=device,sample_per_boost=sample_per_boost,
           independent_literal_scatter_checks=literal_checks,
           scatter_native_sha256=sha(native),
           rank_lower_bounds_by_receiving_and_source_grade=lo,
           calibration_through_order_one_sha256=sha(calibrate) if calibrate else None,
           input_sha256={k:sha(v) for k,v in paths.items()},blocks_sha256=sha(out/'blocks.npz'))
    (out/'receipt.json').write_text(json.dumps(j,indent=2,sort_keys=True)+'\n')
    print(j,flush=True)


if __name__=='__main__':
    t=argparse.ArgumentParser(description=__doc__)
    for k in ('root','native','out'):
        t.add_argument(k,type=Path)
    t.add_argument('--weight',type=int,nargs=4,action='append',required=True)
    t.add_argument('--grades',type=int,nargs='+',required=True)
    t.add_argument('--prime',type=int,default=257)
    t.add_argument('--calibrate',type=Path)
    t.add_argument('--sample-per-boost',type=int,default=0)
    t.add_argument('--cell-budget',type=int,default=10000000)
    t.add_argument('--gpu-project',nargs=3,metavar=('HOST','REMOTE_SCRATCH','PROJECTOR'))
    t.add_argument('--fast-radical-cache',action='store_true',
                   help='Reuse exact exterior representation packets and canonical triple actions.')
    t.add_argument('--split-residues',action='store_true',
                   help='Write a grade grid per residue, sharing the literal reference bank.')
    t.add_argument('--check-literal-scatter',action='store_true',
                   help='Replay selected native scatter columns with independent Python Clifford action.')
    a=t.parse_args()
    bank={};Q={}
    radical={} if a.fast_radical_cache else None
    assert not a.calibrate or (len(a.weight)==1 and not a.split_residues)
    batch=[(a.out,a.grades)]
    if a.split_residues:
        batch=[(a.out/f'r{r}',[g for g in a.grades if g%4==r])
               for r in sorted({g%4 for g in a.grades},reverse=True)]
    for out,grades in batch:
        for w in a.weight:
            o=out if len(a.weight)==1 else out/('w-'+'_'.join(map(str,w)))
            stage(a.root,a.native,o,w,grades,a.prime,a.calibrate,bank,Q,
                  a.sample_per_boost,a.cell_budget,a.gpu_project,radical,a.check_literal_scatter)
