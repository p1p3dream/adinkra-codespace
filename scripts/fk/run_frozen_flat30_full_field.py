#!/usr/bin/env python3
"""Extract a degree-three field basis and optionally replay one normalized literal lift."""
import argparse
import subprocess
import time
from pathlib import Path

import numpy as np

from frozen_flat_literal_dense_field import stage as stage_dense, verify as verify_dense
from merge_frozen_flat30_field_basis import run as merge
from reduce_frozen_flat_signed_coo import run as reduce
from run_frozen_flat_top_bands import stage, gpu
from run_frozen_flat_top_leading import load, put, sh


def call(*args,stdout=None):
    subprocess.run(list(map(str,args)),stdout=stdout,check=True)


def julog(out,*args):
    with out.open('wb') as f:
        call(*args,stdout=f)
    return load(out)


def run(signed,anchor,fixtures,prior,kit,out,prime,root_only=False,min_free_mib=0,fast_literal=False,
        reuse_fit=False,root_tail=12000,peel_address_gib=0):
    assert prime in (257,269,277)
    assert 12000<=root_tail<=32000 and peel_address_gib>=0
    start=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    pth=out/'stage-status.json'
    if pth.is_file() and load(pth)==dict(prime=prime,phase='complete'):
        x=load(out/'field-result.json')
        assert x['prime']==prime and x['anchor_sha256']==sh(anchor/'layout.json')
        if x['verified_full_layout']:
            assert x['full_device_sha256']==sh(out/'full/band-device.json')
        return
    def current(phase):
        put(pth,dict(prime=prime,phase=phase))
    current('compiling field executables')
    macro=f'-DFK_RANK_PRIME={prime}'
    bank=kit/'fk_g27_cartan_rank.cu'
    comp=('/usr/local/cuda/bin/nvcc','-O3','-arch=sm_89',macro)
    commands={
        'peel':('g++','-O3',macro,'-std=c++17',kit/'peel_frozen_sparse_gpu_rank.cc'),
        'restore':('g++','-O3','-march=native','-fopenmp',macro,'-std=c++17',kit/'restore_frozen_sparse_gpu_kernel.cc'),
        'sketch':(*comp,'-DFK_RANK_DEVICE_ONLY',bank,kit/'fk_sparse_prime_sketch_rank.cu','-lcublas'),
        'dense-rank':(*comp,bank,'-lcublas'),
        'dense-kernel':(*comp,'-DFK_RANK_DEVICE_ONLY',bank,kit/'fk_dense_kernel_export.cu','-lcublas'),
        'compile-routes':('g++','-O3','-std=c++17',kit/'compile_frozen_Maxwell_weighted_routes.cc'),
    }
    for name,args in commands.items():
        bin=out/name
        if not bin.is_file():
            tmp=bin.with_suffix('.new')
            call(*args,'-o',tmp)
            tmp.replace(bin)
    current('verifying literal root bases')
    J=load(signed/'layout.json')
    L=load(anchor/'layout.json')
    assert J['highest_weight']==L['highest_weight'] and J['donor_dimension']==L['donor_dimension']
    order=J['minimum_source_momentum_degree']
    assert J['maximum_source_momentum_degree']==order
    assert order==3 or root_only
    summary={}
    for v in J['leading_source_anchor_cases']:
        n=v['name'];m=v['rows'];cols=v['columns'];null=v['independent_Hom_dimension']
        integer=signed/v['signed_coo']; assert sh(integer)==v['signed_sha256']
        raw=out/(n+'.coo');tail=out/(n+'.tail');plan=out/(n+'.plan');comp=out/(n+'.compact.bin')
        reduce(integer,prime,raw)
        if prime==257:assert sh(raw)==v['sha256']
        report=out/(n+'.basis.json');basis=out/(n+'.basis.bin')
        if report.is_file() and basis.is_file():
            c=load(report)
            assert c['prime']==prime and c['basis_sha256']==sh(basis) and c['input_sha256']==sh(raw)
            chk=julog(out/(n+'.resume-verification.json'),out/'restore','verify',m,raw,basis)
            assert chk['nonzero_original_residuals']==0
        else:
            prefix=('prlimit',f'--as={peel_address_gib*2**30}','--') if peel_address_gib else ()
            a=julog(out/(n+'.peel.json'),*prefix,out/'peel',m,cols,raw,
                    root_tail if cols>100000 else 64,tail,plan)
            needed=cols-null-a['sparse_rank']
            if min_free_mib:
                current(f'waiting for device capacity: {n}')
                while min(int(x) for x in subprocess.check_output(
                    ['nvidia-smi','--query-gpu=memory.free','--format=csv,noheader,nounits'],
                    text=True).splitlines())<min_free_mib:
                    time.sleep(15)
            current(f'exact CUDA root rank: {n}')
            b=julog(out/(n+'.sketch.json'),out/'sketch',a['tail_rows'],a['tail_columns'],tail,
                     a['tail_columns']+128,709825,needed,comp)
            assert b['rank_lower_bound']==needed
            c=julog(report,out/'restore',m,raw,plan,comp,basis)
        assert c['basis_columns']==null and c['nonzero_original_residuals']==0
        c.update(input_sha256=sh(raw),basis_sha256=sh(basis),stage257_sha256=v['sha256'])
        put(report,c)
        summary[n]=dict(rows=m,columns=cols,field_rank=cols-null,nullity=null,basis_sha256=sh(basis),
                        full_signed_root_residual_verified=True)
        for q in (raw,tail,plan,comp):q.unlink(missing_ok=True)
    X=out/'merged-source.npz'
    if order==3:
        merge(anchor,signed,out,X,prime,compressed=False)
    if root_only:
        put(out/'root-result.json',dict(prime=prime,root_bases=summary,
            anchor_sha256=sh(anchor/'layout.json'),signed_layout_sha256=sh(signed/'layout.json'),
            source_momentum_degree=order,wide_root_tail_limit=root_tail,
            merged_source_sha256=sh(X) if order==3 else None,
            wall_seconds=time.monotonic()-start))
        current('complete root basis')
        return
    current('contracting literal fitting bands on GPU')
    fit=out/'fit'
    # PBW29 uses odd exterior bands. H24 can lose three slots in A3
    # and one in the metric, while scale25 can lose two slots in A3.
    # Include both lowest reachable grades in the initial rank test.
    if J.get('pbw28_quadratic',False):
        minima=(20,22)  # H23 has the lowest occupied frame grade.
    elif J.get('pbw29_quadratic',False):
        minima=(21,23)
    else:
        minima=(22,22)
    if reuse_fit:
        f=load(fit/'band-stage.json');d=load(fit/'band-device.json')
        assert f['anchor_sha256']==sh(anchor/'layout.json') and f['source_sha256']==sh(X)
        assert f['prior_sha256']==sh(prior/'stage.npz') and f['source_field_prime']==prime
        assert d['input_sha256']==sh(fit/'band-stage.json') and d['prime']==prime
        assert d['output_sha256']==sh(fit/f'band-mod{prime}.npz')
        size=load(fit/'dense-inputs.json')
        assert size['source_row_sha256']==d['output_sha256']
        for name,checksum in size['files'].items():
            assert sh(fit/name)==checksum
    else:
        stage(fixtures,anchor,prior/'stage.npz',fit,*minima,test_source=X,field_source=prime)
        call(out/'compile-routes',fit)
        gpu(prior,fit,prime,gpu_metric_rows=fast_literal,raw_field_output=fast_literal)
        current('staging dense modular rank inputs')
        stage_dense(fit)
    size=load(fit/'dense-inputs.json')
    m,n=(size[k] for k in ('rows','columns'))
    rates=[]
    for b in ('coeff','augmented'):
        width=n+(b=='augmented')
        current(f'exact CUDA literal rank: {b}')
        rec=(load(fit/(b+'-rank.json')) if reuse_fit else
             julog(fit/(b+'-rank.json'),out/'dense-rank',m,width,fit/(b+'.u16c'),1))
        assert rec['prime']==prime and rec['columns']==width
        rates.append(rec['rank'])
    result=dict(donor_dimension=J['donor_dimension'],highest_weight=J['highest_weight'],source_columns=n,
        anchor_sha256=sh(anchor/'layout.json'),signed_layout_sha256=sh(signed/'layout.json'),
        root_bases=summary,prime=prime,embeddings_tested=1,fit_literal_rows=m,
        fit_rank=rates[0],fit_augmented_rank=rates[1],fit_minima=list(minima),verified_full_layout=False,
        characteristic_zero_lift_claim=False)
    if rates[0]==rates[1]:
        current('verifying normalized lift on all literal bands')
        julog(fit/'literal-kernel.json',out/'dense-kernel',m,n+1,rates[0],fit/'augmented.u16c',
              fit/'literal-kernel.bin')
        verify_dense(fit)
        r=load(fit/'dense-witness.json');c=np.array(r['coefficients'],dtype=np.int64)
        with np.load(X) as a:
            v=a['X'];keys=a['source_keys']
        y=np.empty(len(v),dtype=np.uint16)
        for j in range(0,len(y),16384):y[j:j+16384]=(v[j:j+16384].astype(np.int64)@c)%prime
        nonzero=y!=0
        weighted=out/'weighted-source.npz'
        np.savez_compressed(weighted,source_keys=keys[nonzero],X=y[nonzero,None])
        full=out/'full'
        with np.load(anchor/'flat-top-layout.npz') as layout:
            low_a=min(int(k[1:]) for k in layout.files if k.startswith('A') and k[1:].isdigit())
            low_m=min(int(k[6:]) for k in layout.files if k.startswith('Metric') and k[6:].isdigit())
        stage(fixtures,anchor,prior/'stage.npz',full,low_a,low_m,test_source=weighted,field_source=prime)
        call(out/'compile-routes',full)
        gpu(prior,full,prime)
        s=load(full/'band-stage.json'); d=load(full/'band-device.json')
        assert s['complete_literal_layout'] and d['input_sha256']==sh(full/'band-stage.json')
        product=full/f'band-mod{prime}.npz';assert d['output_sha256']==sh(product)
        with np.load(product) as Y,np.load(full/'operands.npz') as U:
            a3,metric=Y['A3'][:,0],Y['metric'][:,0]
            E=U['rhs']; want=(E[:,0]+d['imag']*E[:,1])%prime
        assert len(a3)==L['A3_rows'] and len(metric)==L['metric_rows']
        assert np.any(want) and not np.any((a3-want)%prime) and not np.any(metric%prime)
        result.update(verified_full_layout=True,A3_rows=len(a3),metric_rows=len(metric),
            full_literal_rows=len(a3)+len(metric),imag=d['imag'],weighted_source_sha256=sh(weighted),
            full_device_sha256=sh(full/'band-device.json'),
            fitting_certificate_sha256=sh(fit/'dense-witness.json'))
    result.update(wall_seconds=time.monotonic()-start)
    put(out/'field-result.json',result)
    current('complete')
    print(out/'field-result.json',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for field in ('signed','anchor','fixtures','prior','kit','out'):
        p.add_argument(field,type=Path)
    p.add_argument('--prime',type=int,required=True)
    p.add_argument('--root-only',action='store_true')
    p.add_argument('--min-free-mib',type=int,default=0)
    p.add_argument('--fast-literal',action='store_true')
    p.add_argument('--reuse-fit',action='store_true')
    p.add_argument('--root-tail',type=int,default=12000)
    p.add_argument('--peel-address-gib',type=int,default=0)
    run(**vars(p.parse_args()))
