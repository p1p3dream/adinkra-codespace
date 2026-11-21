#!/usr/bin/env python3
"""Use accepted component fractions to seed shared-denominator reconstruction."""
import argparse
import math
from pathlib import Path

from probe_frozen_flat30_high_precision_coefficients import rational
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load,put,sh


def run(power,out,holdout):
    c=load(power); M=int(c['modulus']); bits=M.bit_length()
    assert M==c['prime']**c['exponent']
    key=(c['common_pivots_sha256'],c['source_coordinates_sha256'])
    residues=list(map(int,c['coefficients']))
    held=[]
    for f in holdout:
        q,x,h=packet(f);p=q['prime']
        assert key==(q['common_pivots_sha256'],q['source_coordinates_sha256'])
        assert M%p and len(q['fields'])==2 and not q.get('inferred_from_one_embedding',False)
        a=list(map(int,x['coefficients'].ravel()));assert len(a)==len(residues)
        held.append((p,a,h))
    assert len({p for p,_,_ in held})>=2
    grid=sorted(set(bits*j//20 for j in (4,6,7,8,9,10,11,12,13,14,16,18,19)))
    def centered(a):
        z=a%M
        return z-M if z>M//2 else z
    def fit(j,a,d):
        return all(d%p and (a-d*v[j])%p==0 for p,v,_ in held)
    d=1
    stages=[];found=[]
    for _ in range(5):
        if math.gcd(d,M)!=1 or any(d%p==0 for p,_,_ in held) or d.bit_length()>=bits:break
        todo=[j for j,z in enumerate(residues) if not fit(j,centered(z*d),d)]
        receipt=dict(seed_denominator_bits=d.bit_length(),entries_not_yet_checking=len(todo))
        stages.append(receipt)
        if not todo:
            found.append(str(d))
            break
        extra=1;steps=0
        for j in todo:
            z=(residues[j]*d)%M
            best=None
            for w in grid:
                N=(1<<w)-1;D=(M-1)//(2*N)
                ans=rational(z,M,N,D)
                if ans is None:continue
                n,g=ans
                if fit(j,n,d*g) and (best is None or max(abs(n),g)<max(map(abs,best))):
                    best=ans
            if best is not None:
                extra=math.lcm(extra,best[1])
                steps+=1
        receipt.update(fracs_from_unsolved_entries=steps,extra_factor_bits=extra.bit_length())
        if extra==1:break
        d*=extra
    put(out,dict(schema='frozen-flat-shared-denominator-from-partial-fractions-v1',
        prime_power_sha256=sh(power),prime_product_bits=bits,prime_power_exponent=c['exponent'],
        common_pivots_sha256=key[0],source_coordinates_sha256=key[1],field_receipts=[],
        holdouts=[dict(prime=p,receipt_sha256=h) for p,_,h in held],
        parameter_grid=grid,stages=stages,first_coefficient_consistent_denominators=found,
        all_shared_denominator_successes=len(found),full_source_reconstruction_claim=False,
        characteristic_zero_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('power',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--holdout',nargs='+',type=Path,required=True)
    run(**vars(a.parse_args()))
