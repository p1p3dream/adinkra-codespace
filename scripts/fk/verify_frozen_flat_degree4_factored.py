#!/usr/bin/env python3
"""Check PBW28 Gaussian root and full literal equations on a fixed lift prefix."""

import argparse
import fcntl
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

from export_frozen_flat_degree4_coefficients import projection
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_rational_factored import apply_literal
from verify_frozen_flat30_rational_roots import check_signed


def assemble(checkpoint,status,n,last):
    p=status['prime']
    assert p==257 and 1<=last<=status['digits_verified'] and p**7<2**62
    digs=status['digits'][:last]
    assert [x['digit'] for x in digs]==list(range(1,last+1))
    out=np.zeros((n,2),dtype=object)
    for i in range(last,0,-7):
        j0=max(0,i-7)
        part=np.zeros((n,2),dtype=np.int64)
        for d in reversed(digs[j0:i]):
            file=checkpoint/f"digit-{d['digit']:04d}.npy"
            assert sh(file)==d['sha256']
            v=np.load(file,mmap_mode='r')
            assert v.shape==(n,2) and v.dtype==np.dtype('<u2') and v.max()<p
            part*=p
            part+=v
        out*=p**(i-j0)
        out+=part.astype(object)
    return out,p**last


def centered(x,M):
    return np.where(x>M//2,x-M,x)


def write_numerators(folder,name,v,D):
    n=max(abs(int(x)).bit_length() for x in v.ravel())
    width=max(1,(n+8)//8)
    path=folder/(name+'.signed-le')
    q=path.with_suffix('.tmp')
    with q.open('wb') as w:
        for batch in np.array_split(v.ravel(),max(1,(v.size+4095)//4096)):
            w.write(b''.join(int(x).to_bytes(width,'little',signed=True) for x in batch))
    q.replace(path)
    return dict(shape=list(v.shape),integer_bytes=width,byte_order='little',
        signed_twos_complement=True,common_denominator=str(D),payload_sha256=sh(path),file=path.name)


def run(kit,anchor,d3_signed,d3_root,d4_signed,d4_root,normalization,checkpoint,
        prior,template,operator_cache,out,last,denominator=None,holdout=None):
    t=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/'.verification.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    final=out/'checked-quartic-full.json'
    den_sha=sh(denominator) if denominator is not None else None
    if final.is_file():
        last_report=load(final)
        assert last_report['digits']==last and last_report['pivot_sha256']==sh(normalization)
        assert last_report.get('proposed_denominator_sha256')==den_sha
        if last_report['full_literal_residuals_zero']:
            return
    f=(checkpoint/'prime-power-status.json').read_bytes()
    S=json.loads(f)
    N=load(normalization)
    assert S['common_pivots_sha256']==sh(normalization)
    ids,n=projection(anchor,d3_root,d4_root,S,N)
    B,M=assemble(checkpoint,S,n,last)
    print('complete coefficient and source prefix assembled',last,'digits',flush=True)
    D=1 if denominator is None else int(denominator.read_text().strip())
    assert D>0 and math.gcd(D,M)==1
    if denominator is not None:
        assert holdout is not None
        B=(B*D)%M
    B=centered(B,M)
    X=B[ids]
    assert not np.any(X[np.setdiff1d(np.arange(len(X)),N['pivot_columns'])])
    with np.load(anchor/'exact-leading-sources.npz') as a:
        E=a['X'].astype(object)
        keys=a['source_keys']
    early,k=E.shape
    assert np.array_equal(B[:k],X[:k])
    beginning=E@B[:k]
    Y=np.vstack((beginning if denominator is not None else centered(beginning%M,M),B[k:]))
    path=template/'source-keys.u32'
    L=np.fromfile(path,dtype='<u4').reshape(-1,3)
    assert S['source_coordinates_sha256']==sh(path)
    assert len(L)==len(Y) and np.array_equal(L[:early],keys)
    if denominator is not None:
        H,F,digest=packet(holdout)
        p=H['prime']
        assert math.gcd(p,D*M)==1
        for attr in ('common_pivots_sha256','source_coordinates_sha256'):
            assert H[attr]==S[attr]
        assert not np.any((X-D*F['coefficients'].astype(object))%p)
        assert not np.any((Y-D*F['weighted_source'].astype(object))%p)
    else:
        digest=None
    print('weighted source coordinates',len(Y),'; starting independent signed root replay',flush=True)
    q=early
    signed={}
    for parent in (d3_signed,d4_signed):
        for z in load(parent/'layout.json')['leading_source_anchor_cases']:
            label=z['name']; end=q+z['columns']
            a=parent/(label+'-coordinates.bin')
            x=parent/z['signed_coo']
            assert sh(a)==z['source_coordinates_sha256'] and sh(x)==z['signed_sha256']==S['signed_root_sha256'][label]
            assert np.array_equal(L[q:end,:2],np.fromfile(a,dtype='<u4').reshape(-1,2))
            assert np.all(L[q:end,2]==int(z['scalar']))
            r=check_signed(x,Y[q:end,0],Y[q:end,1],None if denominator is not None else M)
            assert r['rows']==z['rows']
            assert not r['nonzero_real_residuals'] and not r['nonzero_imag_residuals']
            signed[label]=dict(**r,input_sha256=sh(x))
            print('checked signed root block',label,r['rows'],flush=True)
            q=end
    assert q==len(Y) and sum(v['rows'] for v in signed.values())==5225544
    meta=dict(digits=last,prime=257,prime_power_bits=M.bit_length(),modulus=str(M),
        production_status_sha256=hashlib.sha256(f).hexdigest(),
        checked_digit_sha256=[x['sha256'] for x in S['digits'][:last]],
        pivot_sha256=sh(normalization),source_keys_sha256=sh(path),
        signed_root_checks=signed,checked_signed_root_rows=5225544,
        reconstruction_holdout_sha256=digest,proposed_denominator_sha256=den_sha,
        characteristic_zero_claim=False)
    put(out/'checked-root-prefix.json',meta)
    R=apply_literal(kit,prior,template,anchor/'layout.json',Y,D,out,
        modulus=None if denominator is not None else M,operator_cache=operator_cache,
        bounded_phase_memory=(last>896 or denominator is not None))
    assert R['typed_total_rows']==621944
    ok=R['literal_nonzero_residual_rows']==0
    meta.update(literal=R,full_literal_residuals_zero=ok,
        characteristic_zero_claim=ok and denominator is not None,
        total_wall_seconds=time.monotonic()-t)
    if ok and denominator is not None:
        meta['candidate']={name:write_numerators(out,name,array,D)
            for name,array in (('coefficients',X),('weighted-source',Y))}
        meta['denominator_bits']=D.bit_length()
    put(final,meta)
    print('full factored quartic literal residuals',R['literal_nonzero_residual_rows'],flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('kit','anchor','d3_signed','d3_root','d4_signed','d4_root','normalization',
              'checkpoint','prior','template','operator_cache','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--last',required=True,type=int)
    a.add_argument('--denominator',type=Path)
    a.add_argument('--holdout',type=Path)
    run(**vars(a.parse_args()))
