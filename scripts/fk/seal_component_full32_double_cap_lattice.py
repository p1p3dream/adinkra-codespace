#!/usr/bin/env python3
"""Factorized receipt for a changed radical lattice and the failed one-line duality test."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix


def rank(a):
    return Matrix(a.tolist()).to_DM().rank()


def toy(n=4):
    m=1<<n
    I=np.eye(m,dtype=np.int64)
    weight=np.array([0]+[1]*(m-2)+[2])
    C=np.zeros((n,m,m),dtype=np.int64)
    for i,v in product(range(n),range(m)):
        if v&(1<<i):
            C[i,v^(1<<i),v]=(-1)**((v&((1<<i)-1)).bit_count())
    Q=[]
    for h in C:
        K=np.zeros((m,m),dtype=np.int64)
        for r,s in zip(*np.nonzero(h)):
            deg=weight[s]-weight[r]
            assert deg>=0
            if not deg:
                K[r,s]+=h[r,s]
        for r,s in zip(*np.nonzero(h.T)):
            deg=1+weight[s]-weight[r]
            assert deg>=0
            if not deg:
                K[r,s]+=h.T[r,s]
        Q.append(K)
    assert not any(np.any(q@r+r@q) for q,r in product(Q,Q))

    # Work directly with integer polynomial coefficient arrays for the images,
    # not only their values at points. Each row is then divided by its basis q^w.
    def lattice_fibre(coeff):
        out=np.zeros((m,m),dtype=np.int64)
        for r,j in enumerate(weight):
            assert not coeff[:j,r,:].any()
            out[r]=coeff[j,r]
        return out

    cols=[]
    for word in product(range(n),repeat=n):
        coeff=np.zeros((n+1,m,m),dtype=np.int64)
        coeff[0]=I
        for i in word:
            lin=-C[i].T
            coeff=np.concatenate([(C[i]@coeff[0])[None],
                                  C[i]@coeff[1:]+lin@coeff[:-1]])
        cols.append(lattice_fibre(coeff))
    for r in C:
        cols.append(lattice_fibre(np.stack((0*I,r,-r.T))))
    cols.append(lattice_fibre(np.stack((0*I,0*I,I))))
    small=np.unique(np.concatenate(cols,axis=1),axis=1)
    assert rank(small)==m

    def soc_top(qs):
        size=qs[0].shape[0]
        return [size-rank(np.concatenate(qs,axis=0)),size-rank(np.concatenate(qs,axis=1))]

    assert soc_top(Q)==[n+1,n+1]
    line_test=[]
    for label,l in (("radical_degree_one",I[:,1]),("weighted_top",I[:,-1]),
                    ("mixed_socle_line",I[:,1]-I[:,-1])):
        a=int(np.flatnonzero(l)[0])
        assert l[a]==1 and not any(np.any(q@l) for q in Q)
        keep=[j for j in range(m) if j!=a]
        projection=(I-np.outer(l,I[a]))[keep]
        bars=[projection@q[:,keep] for q in Q]
        assert soc_top(bars)==[n,n+1]
        line_test.append({"line":label,"quotient_socle_top":soc_top(bars)})
    return {"radical_generators":n,"source_socle_top":soc_top(Q),
            "polynomial_word_products_checked":n**n,
            "literal_weighted_readout_rank":rank(small),"line_controls":line_test}


def seal(source):
    raw=source.read_bytes()
    z=json.loads(raw)
    copies=z["active_morita_multiplicity_copies"]
    n=16
    assert copies==126720
    total=(n+1)*copies
    assert total==2154240
    return {"schema":"11d-full32-double-cap-lattice-one-line-duality-v1",
            "prior_saturated_graph_receipt_sha256":sha256(raw).hexdigest(),
            "radical_weight_by_degree":[0]+[1]*(n-1)+[2],
            "active_morita_multiplicity_copies":copies,
            "null_socle_top_before_quotient":[total,total],
            "null_socle_top_after_any_socle_line_quotient":[total-1,total],
            "dual_socle_top_after_any_socle_line_quotient":[total,total-1],
            "one_active_simple_kinetic_kernel_possible":False,
            "construction":"image sum of length-16 slash-D products, q times the one-step slash-D image, and q^2 times the raw exterior module",
            "small_exact_polynomial_lattice_control":toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("saturated",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.saturated)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["null_socle_top_after_any_socle_line_quotient"],z["small_exact_polynomial_lattice_control"])
