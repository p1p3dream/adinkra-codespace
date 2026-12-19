#!/usr/bin/env python3
"""Certify a bounded-height exclusion, not a characteristic-zero obstruction."""
import argparse
from math import isqrt
from pathlib import Path

import numpy as np

from reconstruct_frozen_flat30_gaussian import packet, rational
from run_frozen_flat_top_leading import put


def run(out, training, holdout, weighted_probes):
    M=1; settings=None; Y={}; indices={}; used=[]; fields=[]
    for f in training:
        d,x,h=packet(f)
        p=d['prime']
        assert not d.get('inferred_from_one_embedding',False) and len(d['fields'])==2
        assert p not in used
        labels=(d['common_pivots_sha256'],d['source_coordinates_sha256'])
        if not settings:
            settings=labels
            indices={k:(np.arange(len(y)) if k=='coefficients' else
                        np.linspace(0,len(y)-1,min(len(y),weighted_probes),dtype=np.int64))
                     for k,y in x.items()}
            Y={k:np.zeros((len(ids),2),dtype=object) for k,ids in indices.items()}
        assert settings==labels
        inv=pow(M,-1,p)
        for k,z in Y.items():z+=M*((x[k][indices[k]]-z)*inv%p)
        M*=p; used.append(p); fields.append(dict(prime=p,receipt_sha256=h))
    force=isqrt((M-1)//2)
    assert 2*force*force<M
    tests=[]; pv=[]
    for f in holdout:
        d,x,h=packet(f)
        p=d['prime']
        assert not d.get('inferred_from_one_embedding',False) and len(d['fields'])==2
        assert p not in used and p not in pv
        assert settings==(d['common_pivots_sha256'],d['source_coordinates_sha256'])
        pv.append(p); tests.append((p,x,h))
    evidence={}
    for k,v in Y.items():
        none=fail=0; first_failure=None
        for arr,j in zip(v,indices[k],strict=True):
            for phase,rr in enumerate(arr):
                q=rational(int(rr),M,force)
                if q is None:
                    none+=1
                    if first_failure is None:first_failure=dict(index=int(j),phase=phase,training_value=str(rr))
                    continue
                a,b=q
                for p,x,_ in tests:
                    if b%p==0 or (a-int(x[k][j,phase])*b)%p:
                        fail+=1
                        if first_failure is None:
                            first_failure=dict(index=int(j),phase=phase,training_value=str(rr),
                                unique_pair=[str(a),str(b)],held_prime=p,actual_residue=int(x[k][j,phase]))
                        break
        evidence[k]=dict(probed_gaussian_coordinates=len(v),real_entries_excluded_in_training=none,
                         real_entries_excluded_at_holdout=fail,first_exclusion=first_failure)
    put(out,dict(schema='11d-frozen-flat30-fixed-normalization-height-test-v1',
        train=fields,holdout=[dict(prime=p,receipt_sha256=h) for p,_,h in tests],
        CRT_product=str(M),CRT_bits=M.bit_length(),component_height_bound=str(force),
        height_bound_bits=force.bit_length(),verified_height_limit_exclusion=any(
            z['first_exclusion'] is not None for z in evidence.values()),coordinate_checks=evidence,
        scope='Rational real/imaginary entries with numerators and denominators bounded by B and reductions matching these paired fields; not a general nonexistence claim.'))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    a.add_argument('training',type=Path,nargs='+')
    a.add_argument('--holdout',type=Path,nargs='+',required=True)
    a.add_argument('--weighted-probes',type=int,default=1024)
    run(**vars(a.parse_args()))
