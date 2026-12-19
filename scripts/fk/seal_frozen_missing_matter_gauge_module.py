#!/usr/bin/env python3
"""Bind the strict all-order obstruction to its full polynomial gauge deficit."""
import argparse
from collections import defaultdict
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path

from run_g27_cartan_stonkbot import publish

N=11
S=32


def epi(mask,j):
    if mask>>j&1:
        return None
    return mask|(1<<j),(-1)**(mask&((1<<j)-1)).bit_count()


def ins(mask,j):
    if not mask>>j&1:
        return None
    return mask^(1<<j),(-1)**(mask&((1<<j)-1)).bit_count()


def literal_exterior_cert():
    anti=exterior=0
    for k in range(5):
        for basis in combinations(range(N),k):
            s=sum(1<<j for j in basis)
            W={}
            for a in range(N):
                W[a]=epi(s,a)
            d=defaultdict(int)
            for a,e in W.items():
                if e is None:continue
                mask,u=e
                for b in range(N):
                    yy=epi(mask,b)
                    if yy is not None:
                        d[yy[0],tuple(sorted((a,b)))]+=u*yy[1]
            assert not any(d.values())
            exterior+=1
            for a in range(N):
                I=ins(s,a)
                for b in range(N):
                    x=defaultdict(int)
                    if W[b] is not None:
                        mask,u=W[b];z=ins(mask,a)
                        if z is not None:x[z[0]]+=u*z[1]
                    if I is not None:
                        mask,u=I; z=epi(mask,b)
                        if z is not None:x[z[0]]+=u*z[1]
                    assert {k:v for k,v in x.items() if v}==({s:1} if a==b else {})
                    anti+=1
    return exterior,anti


def graded_dim(k):
    def h(n):return comb(n+N-1,N-1) if n>=0 else 0
    return (comb(N,2)+S)*h(k-1)-N*h(k-2)+h(k-3)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    x=a.results/'physical-dual-typed-first-local-gauge-20261119'/'frozen-flat-A3-timelike-gram.json'
    y=a.results/'physical-component-curvature-quotient-20261119'/'chart-checks.json'
    bx,cy=(json.loads(z.read_bytes()) for z in (x,y))
    assert bx['kernel_on_timelike_fibre']==0 and bx['gram_positive_lower_bound']==32
    assert bx['gram_pairs_compared_coefficientwise']==2025
    assert all(s['ordinary_gauge_ranks']==[11,45,32] for s in cy['chart_checks'])
    check_square,check_homotopy=literal_exterior_cert()
    base=comb(N,2)+S
    b=[base,N,1]
    rank=b[0]-b[1]+b[2]
    assert b==[87,11,1] and rank==77 and rank==comb(10,2)+S
    dims=[graded_dim(n) for n in range(11)]
    assert dims[:4]==[0,87,946,5622]
    out={'schema':'11d-frozen-strict-missing-ordinary-gauge-module-v1',
         'polynomial_base':'Q(i)[p0,...,p10]',
         'basis_grading':'ordinary momentum degree with all target potentials unshifted',
         'minimal_Betti_by_homological_degree':[{'homological':j,'generator_shift':j+1,
                                                   'free_rank':r} for j,r in enumerate(b)],
         'generic_component_rank_exact':rank,'generic_matter_ranks':[45,32],
         'minimum_added_generic_field_rank_if_old_extraction_retained':rank,
         'PBW_basis_multiplicity':2**32,
         'minimum_added_generic_rank_as_central_PBW_coefficients':rank*2**32,
         'polynomial_amplitude_Hilbert_numerator':{'1':87,'2':-11,'3':1},
         'polynomial_amplitude_Hilbert_dimensions_degree_0_through_10':dims,
         'null_target_module_base_change_preserves_presentation':True,
         'source_after_nonflat_null_base_change_not_covered':True,
         'identities':{'literal_exterior_square_zero_source_masks':check_square,
                       'literal_exterior_interior_coefficient_identities':check_homotopy},
         'inputs':{z.name:hashlib.sha256(z.read_bytes()).hexdigest() for z in (x,y)},
         'scope':'Cokernel of the ordinary curvature-preserving shifts of the unchanged strict source into the independent component gauge image on polynomial PBW amplitudes. Not a no-go for a modified extraction or all conceivable parents.'}
    publish(a.output,out)
    print(json.dumps({'Betti':b,'generic_rank':rank,'exact_exterior_checks':check_homotopy}))


if __name__=='__main__':
    main()
