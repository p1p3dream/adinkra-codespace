#!/usr/bin/env python3
"""Produce fixed-normalization Gaussian residues from the signed root matrices."""
import argparse
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from fixed_frozen_flat30_gaussian_lift import field,pair
from merge_frozen_flat30_field_basis import run as merge
from reduce_frozen_flat_signed_coo import run as reduce
from run_frozen_flat_top_leading import load,put,sh


def call(*args,stdout=None):
    subprocess.run(list(map(str,args)),stdout=stdout,check=True)


def julog(out,*args):
    with out.open('wb') as f:call(*args,stdout=f)
    return load(out)


def run(kit,signed,third,earlier,identity,template,pivot,prior,out,count,start,literal_cache=None,
        phase_mask=None,guard_interval=4,prime_list=None,benchmark_literal=False,fast_merge=False,
        exact_conjugate=False):
    out.mkdir(parents=True,exist_ok=True)
    tokens=load(third/'layout.json')['leading_source_anchor_cases']
    sig={v['name']:v for v in load(signed/'layout.json')['leading_source_anchor_cases']}
    ref={v['name']:load(identity/(v['name']+'.basis.json'))['independent_identity_rows'] for v in tokens}
    stage=load(template/'band-stage.json')
    assert stage['literal_pivots_sha256']==sh(pivot)
    for b in tokens:
        n=b['name'];assert sig[n]['sha256']==b['sha256']
        assert sh(signed/sig[n]['signed_coo'])==sig[n]['signed_sha256']
    for k,v in stage['output_sha256'].items():assert sh(template/k)==v
    npz=np.load(template/'operands.npz')
    layout={name:npz[name] for name in npz.files if name!='X'}
    cfg=dict(template=sh(template/'band-stage.json'),pivot=sh(pivot),
        signed_layout=sh(signed/'layout.json'),basis_identity={n:sh(identity/(n+'.basis.json')) for n in ref})
    if literal_cache is not None:
        from cache_frozen_flat30_literal_square import fixed_source,verify_conjugate
        cfg['exact_literal_operator']=sh(literal_cache/'literal-square-operator.json')
        assert load(literal_cache/'literal-square-control.json')['all_entries_match']
    if phase_mask is not None:
        from fixed_frozen_flat30_phase import infer
        cfg['phase_mask']=sh(phase_mask/'phase-mask.json')
        assert guard_interval>=1
    assert not benchmark_literal or literal_cache is not None
    assert not fast_merge or literal_cache is not None
    assert not exact_conjugate or (literal_cache is not None and phase_mask is not None)
    if exact_conjugate:cfg['direct_conjugate_substitution']=True
    if fast_merge:cfg['source_scratch_format']='uncompressed_npz'
    done=[];failed=[]
    def mark(p,phase):
        put(out/'batch-status.json',dict(current_prime=p,phase=phase,completed=done,failed=failed,input_sha256=cfg))
    schedule=(list(map(int,prime_list.read_text().split())) if prime_list is not None
              else range(start-(start-1)%4,1021,-4))
    assert len(schedule)==len(set(schedule)) and all(1021<p<=32749 and p%4==1 for p in schedule)
    if prime_list is not None:cfg['prime_list']=sh(prime_list)
    for p in schedule:
        if any(p%d==0 for d in range(3,int(p**0.5)+1,2)):continue
        dest=out/str(p)
        if (dest/'gaussian-residue.json').is_file() and (dest/'basis-evidence.json').is_file():
            d=load(dest/'gaussian-residue.json')
            assert d['common_pivots_sha256']==sh(pivot) and d['residue_sha256']==sh(dest/'gaussian-residue.npz')
            done.append(p)
            if len(done)>=count:break
            continue
        t=time.monotonic()
        split=t
        times={}
        def timed(name):
            nonlocal split
            now=time.monotonic()
            times[name]=now-split
            split=now
        mark(p,'compiling field kernels')
        try:
            with tempfile.TemporaryDirectory(prefix=f'private-{p}-',dir=out) as tmp:
                w=Path(tmp)
                macro=f'-DFK_RANK_PRIME={p}'
                call('g++','-O3',macro,'-std=c++17',kit/'peel_frozen_sparse_gpu_rank.cc','-o',w/'peel')
                call('g++','-O3','-march=native','-fopenmp',macro,'-std=c++17',
                     kit/'restore_frozen_sparse_gpu_kernel.cc','-o',w/'restore')
                call('/usr/local/cuda/bin/nvcc','-O3','-arch=sm_89','-DFK_RANK_DEVICE_ONLY',macro,
                     kit/'fk_g27_cartan_rank.cu',kit/'fk_sparse_prime_sketch_rank.cu','-lcublas','-o',w/'sketch')
                timed('build_field_executables')
                mark(p,'extracting and verifying root kernels')
                evidence={}
                for b in tokens:
                    n=b['name'];m=b['rows'];cols=b['columns'];null=b['independent_Hom_dimension']
                    a=w/(n+'.coo');tail=w/(n+'.tail');plan=w/(n+'.plan')
                    reduce(signed/sig[n]['signed_coo'],p,a)
                    timed(n+'_pack')
                    z=julog(w/(n+'.peel.json'),w/'peel',m,cols,a,12000 if cols>100000 else 64,tail,plan)
                    timed(n+'_sparse_peel')
                    r=cols-null-z['sparse_rank']
                    b0=w/(n+'.compact.bin');d=julog(w/(n+'.sketch.json'),w/'sketch',
                               z['tail_rows'],z['tail_columns'],tail,z['tail_columns']+128,709825,r,b0)
                    timed(n+'_gpu_tail')
                    assert d['rank_lower_bound']+z['sparse_rank']==cols-null
                    v=w/(n+'.basis.bin'); rec=w/(n+'.basis.json')
                    s=julog(rec,w/'restore',m,a,plan,b0,v)
                    assert s['nonzero_original_residuals']==0 and s['basis_columns']==null
                    if s['independent_identity_rows']!=ref[n]:
                        raise ValueError('root coordinate normalization changed')
                    s.update(input_sha256=sh(a),basis_sha256=sh(v),stage257_sha256=b['sha256'])
                    put(rec,s);evidence[n]=dict(restore=s,sketch=d,peel=z)
                    timed(n+'_restore_and_verify')
                K=w/'source.npz'
                merge(earlier,third,w,K,p,compressed=not fast_merge)
                timed('merge_source')
                benchmark=benchmark_literal and not done
                if literal_cache is None or benchmark:
                    x=np.load(K)['X']
                    X=w/'operands.npz';np.savez(X,X=x,**layout)
                    for key in stage['output_sha256']:
                        if key!='operands.npz':os.link(template/key,w/key)
                    for key in ('A3-route-offsets.u64','A3-routes.bin'):os.link(template/key,w/key)
                    S={**stage,'source_sha256':sh(K),'source_field_prime':p,
                       'output_sha256':{**stage['output_sha256'],X.name:sh(X)}}
                    put(w/'band-stage.json',S)
                    timed('stage_legacy_literal')
                guarded=phase_mask is None or len(done)%guard_interval==0
                for sign,label in ((1,'plus'),(-1,'minus')):
                    if sign==-1 and not guarded:break
                    mark(p,'solving '+label+' embedding')
                    if literal_cache is None:
                        call(os.sys.executable,kit/'run_frozen_flat_top_bands.py','gpu',prior,w,
                             '--prime',p,'--imag-sign',sign)
                        field(w,pivot,w/label)
                    else:fixed_source(literal_cache,pivot,K,p,sign,w/label)
                    timed('evaluate_and_solve_'+label)
                    if benchmark:
                        original=w/('legacy-'+label)
                        call(os.sys.executable,kit/'run_frozen_flat_top_bands.py','gpu',prior,w,
                             '--prime',p,'--imag-sign',sign)
                        field(w,pivot,original)
                        timed('legacy_evaluate_and_solve_'+label)
                        with np.load(w/label/'fixed-vector.npz') as cached, np.load(original/'fixed-vector.npz') as old:
                            assert set(cached.files)==set(old.files)
                            assert all(np.array_equal(cached[key],old[key]) for key in cached.files)
                        timed('verify_literal_parity_'+label)
                if guarded:
                    a=dest if phase_mask is None else w/'actual'
                    pair(w/'plus',w/'minus',a)
                    if phase_mask is not None:
                        d=w/'predicted'
                        infer(w/'plus',phase_mask,d)
                        e,f=(np.load(p/'gaussian-residue.npz') for p in (a,d))
                        if not all(np.array_equal(e[k],f[k]) for k in e.files):
                            mark(p,'phase prediction failed independent conjugate check')
                            raise RuntimeError('phase prediction failed independent conjugate check')
                        dest.mkdir(exist_ok=True)
                        for q in a.iterdir():shutil.copy2(q,dest/q.name)
                else:
                    if exact_conjugate:
                        trial=w/'inferred'
                        try:
                            infer(w/'plus',phase_mask,trial)
                            proof=verify_conjugate(literal_cache,pivot,K,w/'plus',trial)
                        except AssertionError:
                            fixed_source(literal_cache,pivot,K,p,-1,w/'minus')
                            pair(w/'plus',w/'minus',dest)
                            put(dest/'conjugate-substitution.json',dict(
                                prime=p,direct_substitution_rejected=True,full_conjugate_solve=True))
                            guarded=True
                        else:
                            dest.mkdir(exist_ok=True)
                            for f in trial.iterdir():shutil.copy2(f,dest/f.name)
                            put(dest/'conjugate-substitution.json',proof)
                    else:infer(w/'plus',phase_mask,dest)
                timed('seal_pair')
                put(dest/'basis-evidence.json',dict(prime=p,inputs=cfg,submatrices=evidence,
                         wall_seconds=time.monotonic()-t,stages_seconds=times,
                         legacy_literal_parity=benchmark,independent_conjugate=guarded))
        except (ValueError,subprocess.CalledProcessError) as e:
            failed.append(dict(prime=p,error=str(e),phase=load(out/'batch-status.json')['phase']))
            print('skipped field',p,str(e),flush=True)
            continue
        done.append(p)
        print('sealed Gaussian field',p,'elapsed',round(time.monotonic()-t,2),flush=True)
        if len(done)>=count:break
    mark(None,'complete' if len(done)==count else 'insufficient nonsingular fields')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('kit','signed','third','earlier','identity','template','pivot','prior','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--count',type=int,default=8)
    a.add_argument('--start',type=int,default=16001)
    a.add_argument('--literal-cache',type=Path)
    a.add_argument('--phase-mask',type=Path)
    a.add_argument('--guard-interval',type=int,default=4)
    a.add_argument('--prime-list',type=Path)
    a.add_argument('--benchmark-literal',action='store_true')
    a.add_argument('--fast-merge',action='store_true')
    a.add_argument('--exact-conjugate',action='store_true')
    run(**vars(a.parse_args()))
