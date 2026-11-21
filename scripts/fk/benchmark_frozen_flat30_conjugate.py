#!/usr/bin/env python3
"""Compare direct conjugate substitution with two independent full solves."""
import argparse
from pathlib import Path
import time

import numpy as np

from cache_frozen_flat30_literal_square import fixed_source, verify_conjugate
from fixed_frozen_flat30_gaussian_lift import pair
from fixed_frozen_flat30_phase import infer
from merge_frozen_flat30_field_basis import run as merge
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh


def run(root,out):
    out.mkdir(parents=True,exist_ok=True)
    K=out/'source.npz'
    p=16381
    t=time.monotonic()
    merge(root/'gaussian-inputs/earlier',root/'gaussian-inputs/third',root/'p16381',K,p,compressed=False)
    merge_seconds=time.monotonic()-t
    args=(root/'fixed-square-cache',root/'common-pivots.json',K)
    fixed_source(*args,p,1,out/'plus')
    infer(out/'plus',root/'phase-mask',out/'candidate')
    timings=[]
    for _ in range(2):
        t=time.monotonic()
        fixed_source(*args,p,-1,out/'minus')
        timings.append(dict(method='full conjugate solve',seconds=time.monotonic()-t))
        proof=verify_conjugate(*args,out/'plus',out/'candidate')
        timings.append(dict(method='direct conjugate substitution',seconds=proof['wall_seconds']))
    pair(out/'plus',out/'minus',out/'actual')
    d,G,_=packet(out/'candidate')
    A,H=(packet(v)[1] for v in (out/'actual',root/'p16381/fixed/gaussian'))
    assert all(np.array_equal(G[k],A[k]) and np.array_equal(A[k],H[k]) for k in G)
    plus=load(out/'plus/fixed-vector.json')
    mutations=[]
    for name,j in (('weighted_source',0),('coefficients',load(args[1])['pivot_columns'][0])):
        bad=out/('mutation-'+name);bad.mkdir(exist_ok=True)
        r=bad/'gaussian-residue.npz'
        U={k:x.copy() for k,x in G.items()}
        # Change the Gaussian pair without changing the positive embedding.
        i=plus['imag']
        a,b=map(int,U[name][j])
        U[name][j]=((a-i)%p,(b+1)%p)
        np.savez_compressed(r,**U)
        put(bad/'gaussian-residue.json',{**d,'residue_sha256':sh(r)})
        try:verify_conjugate(*args,out/'plus',bad)
        except AssertionError:mutations.append(name)
        else:raise RuntimeError('mutation undetected: '+name)
    put(out/'exact-conjugate-control.json',dict(proof=proof,timings=timings,merge_seconds=merge_seconds,
        independent_old_pair_match=True,mutation_families=mutations))
    print(timings)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('out',type=Path)
    run(**vars(p.parse_args()))
