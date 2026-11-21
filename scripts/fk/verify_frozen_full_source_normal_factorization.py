#!/usr/bin/env python3
"""Verify the source/strict-matter normal filtration and explicit pole bound."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import random


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*u*det([r[:j]+r[j+1:] for r in a[1:]])
               for j,u in enumerate(a[0]))


def val(x,p):
    if not x:
        return 10000
    z=0
    while x%p==0:
        x//=p
        z+=1
    return z


def rank(a,p):
    if not a or not a[0]:
        return 0
    a=[[x%p for x in row] for row in a]
    n=len(a[0])
    z=0
    for k in range(n):
        j=next((i for i in range(z,len(a)) if a[i][k]),None)
        if j is None:
            continue
        a[z],a[j]=a[j],a[z]
        u=pow(a[z][k],-1,p)
        for i in range(z+1,len(a)):
            c=u*a[i][k]
            a[i]=[(x-c*y)%p for x,y in zip(a[i],a[z],strict=True)]
        z+=1
    return z


def verify_lattices():
    # Small independent controls over Z_(5), using all determinantal
    # divisors, not the filtration rule, to obtain the comparison exponents.
    rng=random.Random(331)
    p=5
    maxshift=0
    for trial in range(72):
        n=3+trial%3
        m=trial%(n+1)
        alpha=sorted(rng.randrange(5) for _ in range(n))
        Q=[[int(i==j) for j in range(n)] for i in range(n)]
        for _ in range(2*n):
            i,j=rng.sample(range(n),2)
            c=rng.randrange(-4,5)
            Q[i]=[x+c*y for x,y in zip(Q[i],Q[j],strict=True)]
        assert abs(det(Q))==1
        # W is annihilated mod p by the last n-m rows of Q. The
        # enlargement divides its first m Q-coordinates by p.
        P=[[Q[i][j]*p**(int(i<m)+alpha[j]) for j in range(n)] for i in range(n)]
        base=0
        beta=[]
        for k in range(1,n+1):
            zs=list(itertools.combinations(range(n),k))
            div=min(val(det([[P[i][j] for j in b] for i in a]),p) for a in zs for b in zs)
            beta.append(div-base)
            base=div
        assert all(0<=b-a<=1 for a,b in zip(alpha,beta,strict=True))
        assert sum(beta)-sum(alpha)==m
        w0=0
        for s in range(6):
            ids=[i for i,x in enumerate(alpha) if x<=s]
            w=len(ids)-rank([[Q[i][j] for j in ids] for i in range(m,n)],p)
            assert sum(x<=s for x in beta)==len(ids)-w+w0
            w0=w
        maxshift=max(maxshift,max(b-a for a,b in zip(alpha,beta,strict=True)))
    return {"toy_DVR_controls":72,"largest_coordinate_increment_in_controls":maxshift}


def check(root):
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    p={
        "target_normal":d/"frozen-strict-normal-elementary-divisors.json",
        "raw_top_image":d/"frozen-null-full-source-high-grades.json",
        "raw_top_literal":d/"frozen-null-g31-source-flat-matter-witness.json",
        "generic":d/"frozen-timelike-literal-Cartan-v2-full-exact-rank.json",
        "algebra_dilation":d/"frozen-strict-normal-thickening-bound.json",
    }
    j={k:json.loads(v.read_bytes()) for k,v in p.items()}
    assert j["target_normal"]["normal_exponent_two_or_higher_multiplicity"]==0
    assert j["raw_top_image"]["grade31_A3_high_frame_formal_ranks"]==[576,576]
    assert j["raw_top_literal"]["metric_is_literal_gradient"]
    assert j["raw_top_literal"]["ordinary_G4_and_derived_Rarita_are_zero"]
    expected=j["generic"]["joint_curvature_rank_interval_on_regular_PBW_module"]
    assert expected==[924225306624]*2 and j["generic"]["all_joint_ranks_exact"]
    top=36*256*256
    assert top==j["target_normal"]["socle_rank_first_normal"]==2359296
    pbw=-min(z[0] for z in j["algebra_dilation"]["source_clifford_forward_exponent_interval_by_exterior_degree_in_tau"])
    assert pbw==32
    # Momentum dilation tau^2 requires a tau^-1 factor on the source
    # frame relative to the scale so metric and A3 degrees match.
    source=max(pbw+2+1+1,pbw)
    # Quotient metric retains n n, inverse boost tau^-4; A3 inverse
    # exterior boost tau^-2 and the common explicit dilation tau^-2.
    prec=max(4,2+2)
    assert (source,prec)==(36,4)
    return {
        "schema":"11d-full-frozen-source-normal-factorization-v1",
        "scope":"Ordinary frozen strict source curvature symbol at smooth nonzero null momentum, without the separate hook readout.",
        "input_sha256":{k:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in p.items()},
        "generic_rank_of_full_frozen_ordinary_map":expected[0],
        "first_normal_exponent_one_multiplicity_lower_bound":top,
        "number_of_matter_induced_exponent_increments_upper_bound":j["target_normal"]["normal_exponent_one_multiplicity"],
        "normal_precursor_generalized_inverse_pole_bound":(source+prec)//4,
        "normal_full_source_largest_finite_exponent_upper_bound":(source+prec)//4+1,
        "precursor_to_full_sorted_exponent_increment_upper_bound":1,
        "filtration_correction":"c_F(j) = c_precursor(j) - dim(W intersect S_j) + dim(W intersect S_(j-1))",
        **verify_lattices(),
    }


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("results",type=Path)
    a.add_argument("--output",type=Path)
    b=a.parse_args()
    out=json.dumps(check(b.results),indent=2,sort_keys=True)+"\n"
    if b.output:
        b.output.write_text(out)
    else:
        print(out,end="")
