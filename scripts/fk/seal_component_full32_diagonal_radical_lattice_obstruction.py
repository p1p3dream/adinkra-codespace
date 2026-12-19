#!/usr/bin/env python3
"""Exact controls for the one-simple obstruction on all degree-diagonal null lattices."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np
from sympy import Matrix


def rank(a):
    return Matrix(a.tolist()).to_DM().rank()


def module(pattern):
    n=len(pattern)
    m=1<<n
    Q=np.zeros((n,m,m),dtype=np.int64)
    for i,v in product(range(n),range(m)):
        d=v.bit_count()
        s=(-1)**((v&((1<<i)-1)).bit_count())
        if (v>>i)&1:
            if not pattern[d-1]:
                Q[i,v^(1<<i),v]=s
        elif pattern[d]:
            Q[i,v|(1<<i),v]=s
    assert not any((a@b+b@a).any() for a,b in product(Q,Q))
    return Q


def soc_top(Q):
    m=Q.shape[1]
    return (m-rank(np.concatenate(Q,axis=0)),m-rank(np.concatenate(Q,axis=1)))


def line(Q, parts, expected):
    n,m,_=Q.shape
    l=np.zeros(m,dtype=np.int64)
    for j in parts:
        l[j]=1
    assert not (Q@l).any()
    a=parts[0]
    keep=[j for j in range(m) if j!=a]
    I=np.eye(m,dtype=np.int64)
    P=(I-np.outer(l,I[a]))[keep]
    quotient=P@Q[:,:,keep]
    before,top=soc_top(Q)
    after,qtop=soc_top(quotient)
    r=after-before+1
    assert qtop==top and r==expected
    assert (after-qtop)%2==1
    return {"line_basis_masks":parts,"source_socle_top":[before,top],
            "quotient_socle_top":[after,qtop],"replacement_dimension":r}


def controls():
    down=module((0,0,0,0))
    up=module((1,1,1,1))
    dc=module((1,0,0,1))
    blocked=module((0,1,1,0))
    free=module((0,0,1,1))
    both=np.zeros((4,32,32),dtype=np.int64)
    both[:,:16,:16]=down
    both[:,16:,16:]=dc
    return {
        "all_contractions":line(down,[0],4),
        "all_wedges":line(up,[15],4),
        "interior_sink_and_top_mixed":line(dc,[1,15],0),
        "blocked_endpoint":line(blocked,[0],0),
        "two_unblocked_endpoints_mixed":line(free,[0,15],4),
        "different_patterns_line_across_copies":line(both,[0,31],0),
    }


def seal(prev):
    raw=prev.read_bytes()
    orig=json.loads(raw)
    assert orig["radical_weight_by_degree"]==[0]+15*[1]+[2]
    n=16
    bins=[comb(n,d) for d in range(n+1)]
    assert all(b%2==0 for b in bins[1:-1])
    return {"schema":"11d-diagonal-radical-lattice-one-simple-obstruction-v1",
            "prior_double_cap_receipt_sha256":sha256(raw).hexdigest(),
            "radical_dimension":n,"radical_exterior_dimensions":bins,
            "number_of_uniform_orientation_words_covered_by_proof":2**n,
            "replacement_dimension_for_every_line_values":[0,n],
            "covered_direct_sums":"arbitrary same multiset of degree-diagonal orientations at both momentum signs",
            "one_active_simple_kinetic_kernel_possible":False,
            "small_exact_line_controls":controls()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("double_cap",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.double_cap)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["number_of_uniform_orientation_words_covered_by_proof"],z["small_exact_line_controls"])
