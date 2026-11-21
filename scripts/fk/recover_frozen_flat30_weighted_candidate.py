#!/usr/bin/env python3
"""Recover full source entries from a coefficient-validated denominator."""
import argparse
import gzip
import json
import math
from pathlib import Path
import time

import numpy as np

from probe_frozen_flat30_high_precision_coefficients import rational
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_prime_power import assemble


def run(root,digits,coefficient_receipt,out,training,holdout):
    t=time.monotonic()
    known=load(coefficient_receipt)
    q,b,Y0,M0=assemble(root,digits)
    d0s=list(map(int,known['first_coefficient_consistent_denominators']))
    assert d0s and all(v>0 and math.gcd(v,M0)==1 for v in d0s)
    keys=('common_pivots_sha256','source_coordinates_sha256')
    assert all(b[k]==known[k] for k in keys)
    assert known['prime_power_exponent']==q['digits_verified']
    held=[]
    for f in holdout:
        z,x,h=packet(f);p=z['prime']
        assert all(z[k]==b[k] for k in keys)
        assert not z.get('inferred_from_one_embedding',False) and len(z['fields'])==2
        held.append((p,x,h))
    assert set((p,h) for p,_,h in held)==set((v['prime'],v['receipt_sha256']) for v in known['holdouts'])
    assert all(M0%p for p,_,_ in held)
    attempts=[]
    def center(a,d,M):
        x=a*d%M
        return np.where(x>M//2,x-M,x)

    def mismatches(key,x,d):
        for p,y,_ in held:
            assert d%p
            y=y[key].ravel().astype(np.int64)
            yield np.flatnonzero((x-d*y.astype(object))%p)

    recovered=None
    for use_fields in (False,True):
        M=M0
        Y={k:v.ravel().copy() for k,v in Y0.items()}
        applied=[]
        if use_fields:
            for f in training:
                z,x,h=packet(f);p=z['prime']
                assert all(z[k]==b[k] for k in keys) and p not in [p0 for p0,_,_ in held]
                u=pow(M,-1,p)
                for k,v in Y.items():v+=M*((x[k].ravel()-v)*u%p)
                M*=p;applied.append((p,h))
            assert set(applied)==set((v['prime'],v['receipt_sha256']) for v in known['field_receipts'])
        for d0 in d0s:
            if math.gcd(d0,M)!=1 or any(d0%p==0 for p,_,_ in held):continue
            denom=d0
            for step in range(2):
                nums={k:center(y,denom,M) for k,y in Y.items()}
                bad={k:np.unique(np.concatenate(list(mismatches(k,x,denom)))) for k,x in nums.items()}
                attempts.append(dict(precision=M.bit_length(),initial=d0.bit_length(),common=denom.bit_length(),
                                     failed={k:len(v) for k,v in bad.items()}))
                print('precision',M.bit_length(),'denominator',denom.bit_length(),
                      'failed entries',attempts[-1]['failed'],flush=True)
                if all(not len(v) for v in bad.values()):
                    recovered=(denom,nums,M,applied)
                    break
                if step or len(bad['coefficients']):break
                # Fit any additional factor using the worst weighted entries.
                xb=Y['weighted_source']
                probes=bad['weighted_source']
                if len(probes)>512:probes=probes[np.linspace(0,len(probes)-1,512,dtype=int)]
                nbound=(1<<(3*M.bit_length()//4))-1
                dbound=(M-1)//(2*nbound)
                extra=1;passes=0
                for j in probes:
                    v=(int(xb[j])*denom)%M
                    ans=rational(v,M,nbound,dbound)
                    if ans is None:continue
                    n,d=ans
                    if any(d%p==0 or (n-int(y['weighted_source'].ravel()[j])*denom*d)%p for p,y,_ in held):
                        continue
                    passes+=1
                    extra=math.lcm(extra,d)
                attempts[-1].update(extra_multiplier_bits=extra.bit_length(),extra_sample_passes=passes)
                if extra==1 or math.gcd(extra,M)!=1 or any(extra%p==0 for p,_,_ in held):break
                denom*=extra
            if recovered is not None:break
        if recovered is not None:break
    report=dict(attempts=attempts,complete_candidate=False,characteristic_zero_claim=False,
        prime_power_status_sha256=sh(digits/'prime-power-status.json'),
        coefficient_receipt_sha256=sh(coefficient_receipt),
        holdouts=[dict(prime=p,receipt_sha256=h) for p,_,h in held])
    if recovered:
        denom,nums,M,applied=recovered
        packet_weights={}
        for k,x in nums.items():
            entries=[]
            for a in x:
                g=math.gcd(a,denom)
                entries.append((a//g,denom//g))
            packet_weights[k]=dict(shape=list(Y0[k].shape),values=entries)
        f=out.with_suffix('.candidate.json.gz')
        with gzip.open(f,'wt') as body:json.dump(packet_weights,body,separators=(',',':'))
        report.update(complete_candidate=True,prime_product_bits=M.bit_length(),field_receipts=applied,
            common_denominator_bits=denom.bit_length(),candidate_file=f.name,candidate_sha256=sh(f))
    report['wall_seconds']=time.monotonic()-t
    put(out,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','digits','coefficient_receipt','out'):p.add_argument(k,type=Path)
    p.add_argument('training',nargs='*',type=Path);p.add_argument('--holdout',nargs='+',type=Path,required=True)
    run(**vars(p.parse_args()))
