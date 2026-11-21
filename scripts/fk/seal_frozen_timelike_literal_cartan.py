#!/usr/bin/env python3
"""Replay small literal timelike Cartan matrices and extract exact highest ranks."""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shlex
import struct
import subprocess

import numpy as np

from preflight_frozen_timelike_cartan_rank import neg,signed_orbit
from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_gaussian_Cartan import gaussian_rank,gaussian_rank_native
from verify_descendant_prolongation_certificate import sha
from verify_frozen_timelike_metric_rank import RHO,irrep_dimension,plus


def rank(A,p):
    A=np.asarray(A,dtype=np.int64).copy()
    r=0
    for c in range(A.shape[1]):
        a=np.flatnonzero(A[r:,c])
        if not len(a):continue
        z=r+int(a[0])
        A[[r,z]]=A[[z,r]]
        A[r]=(A[r]*pow(int(A[r,c]),-1,p))%p
        A[r+1:]=(A[r+1:]-A[r+1:,c,None]*A[r])%p
        r+=1
        if r==A.shape[0]:break
    return r


@lru_cache(None)
def chamber(w):
    a=sorted(map(abs,w),reverse=True)
    if sum(v<0 for v in w)%2:
        a[-1]=-a[-1]
    return tuple(a)


def highest_ranks(plan,exact):
    rho=signed_orbit(RHO)
    out=[]
    for w in sorted(plan):
        require={}
        for u,s in rho.items():
            v=chamber(plus(plus(w,RHO),neg(u)))
            if v in plan:require[v]=require.get(v,0)+s
        require={v:s for v,s in require.items() if s}
        if not set(require)<=set(exact):continue
        m=sum(s*plan[v]['exact_metric_rank'] for v,s in require.items())
        j=sum(s*exact[v] for v,s in require.items())
        upper=sum(s*plan[v]['joint_rank_upper_bound'] for v,s in require.items())
        d=irrep_dimension(w)
        assert upper>=j>=m>=0
        if upper-m:
            out.append({'highest_weight_doubled':w,'irrep_dimension':d,
                        'metric_multiplicity':m,'joint_multiplicity':j,
                        'conditioned_A3_multiplicity':j-m,
                        'conditioned_A3_prior_upper_multiplicity':upper-m,
                        'extra_exact_missing_A3_rank_from_this_sector':d*(upper-j),
                        'conditioned_A3_actual_rank_contribution':d*(j-m),
                        'Weyl_denominator_weight_ranks':[[v,s,exact[v]] for v,s in sorted(require.items())]})
    return out


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for s in ('plan','stage257','matrices257','stage509','matrices509','output'):
        a.add_argument(s,type=Path)
    a.add_argument('--remote')
    a.add_argument('--runner',default='gpu_timelike')
    a.add_argument('--gpu-wire',type=Path)
    a.add_argument('--exact-gaussian',type=Path,action='append',default=[])
    a.add_argument('--flint',type=Path)
    a.add_argument('--extra-stage',nargs=4,type=Path,action='append',default=[],metavar=('JSON257','DIR257','JSON509','DIR509'))
    z=a.parse_args()
    P=json.loads(z.plan.read_bytes())
    plan={tuple(x['doubled_weight']):x for x in P['blocks']}
    Z=[json.loads(f.read_bytes()) for f in z.exact_gaussian]
    rational={}
    for A in Z:
        for q in A['blocks']:
            w=tuple(q['doubled_weight'])
            assert w not in rational
            rational[w]=(q,A)
    x,y=[json.loads(f.read_bytes()) for f in (z.stage257,z.stage509)]
    assert x['inputs']==y['inputs'] and (x['prime'],y['prime'])==(257,509)
    assert all(A.get('scale_bank_uses_typed_metric_normalization') for A in (x,y,*Z))
    assert all(A['input_plan_sha256']==x['inputs']['plan'] for A in Z)
    AA,BB=({tuple(q['doubled_weight']):(q,D) for q in L['blocks']}
           for L,D in ((x,z.matrices257),(y,z.matrices509)))
    staged=[sha(z.stage257),sha(z.stage509)]
    for f,g,u,v in z.extra_stage:
        for p,part,ds,dct in ((257,f,g,AA),(509,u,v,BB)):
            A=json.loads(part.read_bytes())
            assert A['prime']==p and A['inputs']==x['inputs']
            assert A.get('scale_bank_uses_typed_metric_normalization')
            for q in A['blocks']:
                w=tuple(q['doubled_weight'])
                assert w not in dct
                dct[w]=(q,ds)
            staged.append(sha(part))
    jobs=[]
    cells=[]
    count=0
    cases=[]
    E={}
    for w in sorted(AA.keys() & BB.keys()):
        pair=(AA[w],BB[w]); ref=plan[w]
        n,m=ref['columns'],ref['rows']
        h=ref['metric_rows']
        matrices=[]
        for rec,home in pair:
            f=home/rec['file']
            assert (rec['rows'],rec['columns'],rec['metric_rows'])==(m,n,h)
            assert rec['all_nonzero_Cartan_outputs_resolved'] and sha(f)==rec['sha256']
            matrices.append(np.fromfile(f,dtype='<u2').astype(np.int64).reshape(m,n))
        T,U=matrices
        ranks=[rank(T,257),rank(U,509)]
        metric=[rank(T[:h],257),rank(U[:h],509)]
        assert max(ranks)<=ref['joint_rank_upper_bound']
        assert metric==[ref['exact_metric_rank']]*2
        assert np.all(T<257) and np.all(U<509)
        C=T+257*((U-T)*pow(257,-1,509)%509)
        assert np.array_equal(C%257,T) and np.array_equal(C%509,U)
        if n and m:
            assert m<=512 and n<=1024
            jobs.append((count,m,n,ranks))
            cells.append(C.astype('<i4').tobytes())
            count+=m*n
        exact=max(ranks)==ref['joint_rank_upper_bound']
        if w in rational:
            t,G=rational[w]
            assert (t['rows'],t['columns'],t['metric_rows'])==(m,n,h)
            assert t['exact_metric_rank']==metric[0]
            table=t['D_times_joint_Gaussian_matrix']
            if t['nonzero_fraction_free_pivots'] is not None:
                rr,pp=gaussian_rank(table)
                assert json.dumps(pp)==json.dumps(t['nonzero_fraction_free_pivots'])
            else:
                assert z.flint and sha(z.flint)==G['rank_library_sha256']
                rr=gaussian_rank_native(table,z.flint)
            assert rr==t['exact_joint_rank']
            assert max(ranks)<=rr<=ref['joint_rank_upper_bound']
            for p,A0 in ((257,T),(509,U)):
                I=next(i for i in range(1,p) if i*i%p==p-1)
                d=pow(G['scale_D'],-1,p)
                assert all((a+I*b)*d%p==A0[i,j] for i,row in enumerate(table) for j,(a,b) in enumerate(row))
            E[w]=rr
            exact=True
        elif exact:E[w]=max(ranks)
        cases.append({**ref,'stage_sha256_by_prime':[u['sha256'] for u,_ in pair],
                      'joint_rank_by_prime':ranks,'metric_rank_by_prime':metric,
                      'conditioned_A3_rank_lower_bound':E.get(w,max(ranks))-metric[0],
                      'joint_rank_exact':exact})
    assert cases
    gpu={}
    if z.remote:
        raw=b'FKPRMR01'+struct.pack('<2I',len(jobs),count)+b''.join(struct.pack('<3I',*q[:3]) for q in jobs)+b''.join(cells)
        if z.gpu_wire:z.gpu_wire.write_bytes(raw)
        loc=shlex.quote(z.remote)
        exe=shlex.quote('./'+z.runner)
        cmd=f'cd {loc}; f=$(mktemp ./cartans.XXXXXXXX); cat > "$f"; sha256sum "$f"; {exe} "$f"'
        res=subprocess.run(['ssh','-o','BatchMode=yes','brandon@stonkbot',cmd],
                           input=raw,capture_output=True,check=True,timeout=120)
        h=hashlib.sha256(raw).hexdigest()
        h0,*r=res.stdout.decode().splitlines()
        assert h0.split()[0]==h and len(r)==2
        for k,(line,p) in enumerate(zip(r,(257,509),strict=True)):
            p0,*rr=map(int,line.split())
            assert p0==p and rr==[q[3][k] for q in jobs]
        gpu={'input_sha256':h,'nonempty_GPU_blocks_matched_at_both_primes':len(jobs),
             'kernel_events':res.stderr.decode().splitlines()}
    hi=highest_ranks(plan,E)
    out={'schema':'11d-frozen-timelike-literal-Cartan-rank-certificate-v1',
         'plan_sha256':sha(z.plan),'literal_plan_inputs':x['inputs'],
         'staging_receipt_sha256':staged,
         'scale_bank_uses_typed_metric_normalization':True,
         'primes':[257,509],'total_staged_Cartan_weights':len(cases),
         'certified_exact_Cartan_weights':len(E),'exact_conditioned_A3_highest_weight_sectors':hi,
         'exact_nonzero_conditioned_A3_highest_weight_sectors':[q for q in hi if q['conditioned_A3_multiplicity']],
         'conditioned_A3_rank_lower_bound_from_exact_highest_weights':sum(q['conditioned_A3_actual_rank_contribution'] for q in hi),
         'extra_exact_missing_A3_rank_beyond_prior_capacity':sum(q['extra_exact_missing_A3_rank_from_this_sector'] for q in hi),
         'exact_gaussian_input_sha256':[sha(f) for f in z.exact_gaussian],
         'GPU':gpu,'blocks':cases,
         'scope':'Literal ordinary metric and strict A3 at timelike momentum. Weyl denominator identities used only on exact completed Cartan weight ranks; no extrapolation of unstaged weights.'}
    publish(z.output,out)
    print(len(E),len(cases),len(hi),out['conditioned_A3_rank_lower_bound_from_exact_highest_weights'],gpu,flush=True)


if __name__=='__main__':
    main()
