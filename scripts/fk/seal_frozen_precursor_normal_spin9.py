#!/usr/bin/env python3
"""Restrict the exact timelike image and bound its normal loss by Spin(9) type."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import S,V,ZERO,actual_fock,exterior,prodchar,symmetric
from classify_frozen_g27_cartan_deficit import RHO,dimension
from seal_frozen_precursor_normal_rank_floor import char_dims,ext
from verify_descendant_prolongation_certificate import sha


def restrict(image):
    out=Counter()
    for band in image['blocks']:
        assert sum(b['multiplicity']*b['irrep_dimension'] for b in band['joint_image'])==band['image_dimension']
        for b in band['joint_image']:
            a=b['doubled_highest_weight']
            assert a[0]>=a[1]>=a[2]>=a[3]>=abs(a[4])
            assert len(set(x%2 for x in a))==1
            # D5 -> B4: multiplicity-free integral interlacing at fixed parity.
            parts=list(product(*(range(lo,hi+1,2) for lo,hi in zip(
                [a[1],a[2],a[3],abs(a[4])],a[:4],strict=True))))
            assert sum(dimension(w) for w in parts)==b['irrep_dimension']
            for w in parts:out[w]+=b['multiplicity']
    return out


def twist(highest,weights):
    ans=Counter()
    for a,n in highest.items():
        for b,m in weights.items():
            t=tuple(x+y+z for x,y,z in zip(a,b,RHO,strict=True))
            s=tuple(map(abs,t))
            if not min(s) or len(set(s))!=4:continue
            sg=prod(1 if x>0 else -1 for x in t)*(-1)**sum(s[i]<s[j] for i,j in combinations(range(4),2))
            w=tuple(x-y for x,y in zip(sorted(s,reverse=True),RHO,strict=True))
            assert w[0]>=w[1]>=w[2]>=w[3]>=0
            ans[w]+=n*m*sg
    assert all(n>=0 for n in ans.values())
    return +ans


def grade_chars(F):
    rows={}
    v,s,z=Counter(V),Counter(S),Counter({ZERO:1})
    h=prodchar(v,s)
    B=(symmetric(V,2)+exterior(V,2),exterior(V,3)+v+v,exterior(V,2)+z)
    for r in range(-2,19):
        a=prodchar(s,ext(r+1))+prodchar(h+z,ext(r))+prodchar(h,ext(r-1))+prodchar(s,ext(r-2))
        g=ext(r)+prodchar(v,ext(r-1))+ext(r-2)
        t=sum((prodchar(x,ext(r+k)) for k,x in enumerate(B)),Counter())
        A,G,T=(char_dims(prodchar(x,F)) for x in (a,g,t))
        assert all(A[w]>=n for w,n in G.items())
        rows[-2*r]=A,A-G,T
    return rows


def verify(results):
    root=results/'physical-dual-typed-first-local-gauge-20261119'
    d=root/'frozen-null-flat-source-all-grades-20261119'
    p=dict(generic=root/'frozen-timelike-complete-ordinary-image-quotient-characters.json',
           rank_floor=d/'positive-normal-rank-floor.json',
           null_clifford=results/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json')
    generic,floor,cl=[json.loads(f.read_text()) for f in p.values()]
    F=Counter(actual_fock(cl).values())
    B=restrict(generic)
    # At nonzero q the radical Clifford factor is End(W). Keeping one
    # simple left active column retains the dual of its radical spinor W.
    J=twist(B,F)
    assert sum(dimension(w)*n for w,n in B.items())==generic['exact_joint_ordinary_curvature_rank_on_minimal_module']
    assert sum(dimension(w)*n for w,n in J.items())*256==floor['generic_precursor_and_curvature_rank']
    b=grade_chars(F)
    for beta,(a,s,t) in b.items():
        g=-beta-1
        q=floor['graded_bounds_on_minimal_active_column'][str(g)]
        assert sum(dimension(w)*min(s[w],n) for w,n in t.items())==q['spin9_ceiling']

    out=[]
    by_max=Counter()
    for w,n in sorted(J.items()):
        cap=sum(min(s[w],t[w]) for a,s,t in b.values())
        lo=max(0,n-cap)
        # The weighted rank profile uses one row and column per nonzero
        # diagonal factor. Only permitted weights can support that pivot.
        gap=[(beta-alpha)//4 for alpha,(a,_,_) in b.items() for beta,(_,_,t) in b.items()
             if a[w] and t[w] and beta>=alpha and (beta-alpha)%4==0]
        assert gap
        e=max(gap)
        if lo:assert e>0
        by_max[e]+=lo*dimension(w)*256
        out.append(dict(doubled_highest_weight=w,irrep_dimension=dimension(w),generic_multiplicity=n,
                        null_unit_multiplicity_upper_bound=min(n,cap),positive_multiplicity_lower_bound=lo,
                        exponent_ceiling=e))
    assert len(J)==156 and sum(x['positive_multiplicity_lower_bound']>0 for x in out)==144
    assert sum(by_max.values())==floor['precursor_positive_normal_factors_lower_bound']
    assert max(by_max)<=10
    return dict(schema='11d-frozen-precursor-normal-spin9-multiplicity-bounds-v1',
                input_sha256={k:sha(v) for k,v in p.items()},
                generic_spin9_types=len(J),types_with_forced_precursor_normal_torsion=144,
                precursor_positive_factor_lower_bounds_by_type_exponent_ceiling=dict(sorted(by_max.items())),
                spin9_types=out,
                scope='Generic exact ranks and structural unit and exponent caps. No claim of exact positive exponents.')


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    print(json.dumps(verify(a.parse_args().results),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
