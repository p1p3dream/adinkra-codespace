#!/usr/bin/env python3
"""Real signed-permutation Cl(32,0) carrier with both authenticated old compressions."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,inertia,sha


def prefix(n):
    """Bit i is the parity of the bits strictly below it."""
    for j in (1,2,4,8,16):
        n = n ^ (n << j)
    return n << 1


def monomial_sign(a,b):
    return (-1)**((int(a)&prefix(int(b))).bit_count()%2)


def array_parity(a):
    for j in (16,8,4,2,1):
        a = a ^ (a >> j)
    return a & 1


def signed_carrier():
    # Generator a is indexed by the five-bit evaluation point a.
    monomials = [()] + [(i,) for i in range(5)] + list(combinations(range(5),2))
    cols = [sum((int(all((a>>i)&1 for i in word))<<j) for j,word in enumerate(monomials))
            for a in range(S)]
    rows = [sum(((c>>j)&1)<<a for a,c in enumerate(cols)) for j in range(len(monomials))]
    assert len(rows)==16
    assert all(not (w.bit_count()%4) for w in rows)
    assert all(not ((w&u).bit_count()%2) for w in rows for u in rows)
    epsilon = {0:1}
    for u in rows:
        new={w^u:sgn*monomial_sign(w,u) for w,sgn in epsilon.items()}
        assert not epsilon.keys() & new.keys()
        epsilon.update(new)
    assert len(epsilon)==2**16
    weights=Counter(w.bit_count() for w in epsilon)
    assert min(k for k in weights if k)==8
    assert all(not (k%4) for k in weights)

    # A linear section of the syndrome map, recorded via sparse GF(2) pivots.
    pivots={}
    for a,c in enumerate(cols):
        mask=1<<a
        while c:
            i=c.bit_length()-1
            if i not in pivots:
                pivots[i]=(c,mask)
                break
            w,v=pivots[i]
            c^=w
            mask^=v
    assert len(pivots)==16
    units=[]
    for j in range(16):
        c=1<<j
        mask=0
        while c:
            i=c.bit_length()-1
            w,v=pivots[i]
            c^=w
            mask^=v
        units.append(mask)
    representatives=np.zeros(2**16,dtype=np.uint32)
    for s in range(1,2**16):
        low=s&-s
        representatives[s]=int(representatives[s^low])^units[low.bit_length()-1]
    for j,w in enumerate(rows):
        assert np.array_equal(array_parity(representatives&np.uint32(w)),
                              (np.arange(2**16,dtype=np.uint32)>>j)&1)

    states=np.arange(2**16,dtype=np.int32)
    shifts=np.array(cols,dtype=np.int32)[:,None]^states
    signs=[]
    for a,c in enumerate(cols):
        codeword=int(representatives[c])^(1<<a)
        r=representatives[shifts[a]]
        lower=np.uint32((1<<a)-1)
        prefix_mask=np.uint32(prefix(codeword)&0xffffffff)
        sign=epsilon[codeword]*(1-2*array_parity((representatives&lower)).astype(np.int8))
        sign=sign*(1-2*array_parity(r&prefix_mask).astype(np.int8))
        signs.append(sign)
    signs=np.stack(signs)
    assert np.all(np.abs(signs)==1)
    assert np.array_equal(shifts&1,np.broadcast_to((states&1)^1,shifts.shape))
    for a,b in PAIRS:
        if a==b:
            assert np.array_equal(shifts[a,shifts[a]],states)
            assert np.all(signs[a,shifts[a]]*signs[a]==1)
        else:
            assert np.array_equal(shifts[a,shifts[b]],shifts[b,shifts[a]])
            assert not (signs[a,shifts[b]]*signs[b]+signs[b,shifts[a]]*signs[a]).any()
    mutated=signs[0].copy()
    mutated[0]*=-1
    mutant=int(np.count_nonzero(mutated[shifts[0]]*mutated!=1))
    assert mutant==2
    return shifts,signs,dict(sorted(weights.items())),mutant


def seal(root,witt):
    w=json.loads(witt.read_bytes())
    labels=w["source_sha256"]
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    b=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    assert sha(q)==labels["six_FB_and_BF"] and sha(e)==labels["Euler"]
    assert sha(b)==labels["bosonic_homotopy"]
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    eo,_=header(e,b"EQSUSYP1","<6IQ4i")
    bo,_=header(b,b"BOSGAUH1","<4IQ")
    kappa=np.memmap(b,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    assert np.array_equal(kappa[0], [int(a==b) for a,b in PAIRS])
    bf=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    f6=np.memmap(q,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))[0]
    kb=np.memmap(e,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    ef=np.memmap(e,dtype="<i2",mode="r",offset=eo+kb.nbytes,shape=(D,F,F))[0]
    fields=list(combinations_with_replacement(range(D),2))+list(combinations(range(D),3))
    bi=[i for i,axes in enumerate(fields) if 0 not in axes]
    bg=[i for i,axes in enumerate(fields) if 0 in axes]
    assert (len(bi),len(bg),F-S)==(175,56,320)
    assert not bf[:,bi,:S].any() and not f6[:,S:,:][:,:,bg].any()
    bq=bf[:,bi,S:]
    fq=f6[:,S:,:][:,:,bi]
    even4=-kb[0][np.ix_(bi,bi)].astype(np.int64)
    even4[55:,:]*=2
    odd=ef[S:,S:].astype(np.int64)
    assert np.array_equal(even4,even4.T) and np.array_equal(odd,odd.T)
    estat,_=inertia(even4)
    fstat,_=inertia(odd)
    assert estat==[174,1,0] and fstat==[288,32,0]
    # Old adjoint equality is exactly what fixes the old compression at -e0.
    assert (6*175*int(np.max(np.abs(even4)))*int(np.max(np.abs(bq)))+
            4*320*int(np.max(np.abs(fq)))*int(np.max(np.abs(odd))))<2**53
    left=6*(even4.astype(np.float64)@bq.astype(np.float64))
    right=4*(fq.transpose(0,2,1).astype(np.float64)@odd.astype(np.float64))
    assert np.array_equal(left,right)

    shifts,signs,weights,mutant=signed_carrier()
    eb=np.arange(175,dtype=np.int32)<<6
    of=(np.arange(175,175+320,dtype=np.int32)<<6)|1
    old_image_even=shifts[:,of]
    old_image_odd=shifts[:,eb]
    assert len(np.unique(np.r_[eb,old_image_even.ravel()]))==len(eb)+old_image_even.size
    assert len(np.unique(np.r_[of,old_image_odd.ravel()]))==len(of)+old_image_odd.size
    assert np.all((old_image_even&1)==0) and np.all((old_image_odd&1)==1)

    # Sparse prescriptions for projection columns. On old seeds the projections
    # are identities; here store the independently indexed one-step columns.
    pe={}
    pf6={}
    for a in range(S):
        for j,u in enumerate(of):
            pe[int(old_image_even[a,j])]=signs[a,u]*bq[a,:,j]
        for j,u in enumerate(eb):
            pf6[int(old_image_odd[a,j])]=signs[a,u]*fq[a,:,j]
    cells=0
    for a in range(S):
        test_b=np.stack([pe[int(shifts[a,u])]*signs[a,u] for u in of],axis=1)
        test_f=np.stack([pf6[int(shifts[a,u])]*signs[a,u] for u in eb],axis=1)
        assert np.array_equal(test_b,bq[a]) and np.array_equal(test_f,fq[a])
        cells+=test_b.size+test_f.size
    assert cells==2*S*175*320

    # Affine interpolation control at charge zero. Write F for the full
    # positive one-charge F block and C=F^T K_F F. The even endpoint
    # anticommutator is K_B^-1 C-C^-1 K_B, so it vanishes iff
    # C K_B^-1 C=K_B. Compute a single diagonal of the latter using
    # the sparse inverse/transposed shears, never a full matrix.
    a,i=0,0
    start=int(eb[i])
    target=int(shifts[a,start])
    target_sign=int(signs[a,start])
    odd_old6=odd@fq[a,:,i].astype(np.int64)
    odd_coset36=np.zeros(2**16,dtype=np.int64)
    odd_coset36[of]=6*odd_old6
    odd_coset36[target]=36*target_sign
    for address,column in pf6.items():
        odd_coset36[address]+=int(column.astype(np.int64)@odd_old6)
    # Q in the coset basis is a symmetric signed permutation.
    even_coset36=signs[a]*odd_coset36[shifts[a]]
    old_num=even_coset36[eb].copy()
    ccol36=even_coset36.copy()
    for address,column in pe.items():
        ccol36[address]-=int(column.astype(np.int64)@old_num)
    ccol36[eb]=0
    assert (2**16)*int(np.max(np.abs(ccol36)))**2<2**63
    u=Matrix(old_num.tolist())
    old_contribution=Fraction(str((4*u.T*Matrix(even4.tolist()).inv(method="DM")*u)[0]))
    aux_contribution=int(ccol36@ccol36)
    test=(old_contribution+aux_contribution)/1296-Fraction(int(even4[i,i]),4)
    assert test
    return {
        "schema":"11d-minimal-real-paired-timelike-clifford-carrier-v1",
        "input_sha256":{"witt":sha(witt),"BF_FB6":labels["six_FB_and_BF"],
                        "Euler":labels["Euler"],"boson_homotopy":labels["bosonic_homotopy"]},
        "binary_code":{"name":"RM(2,5)","length":32,"dimension":16,
                       "minimum_weight":8,"enumerated_weight_distribution":weights},
        "signed_monomial_state_count":2**16,"full_quotient_even_odd":[32768,32768],
        "old_quotient_even_odd":[175,320],"complement_even_odd":[32593,32448],
        "clifford_charge_pair_state_checks":len(PAIRS)*(2**16),
        "wrong_generator_sign_nonzero_square_cells":mutant,
        "positive_old_compression_cells":cells,
        "old_timelike_kinetic_adjoint_cells":int(left.size),
        "coordinate_kinetic_inertias_even_odd":[estat,fstat],
        "image_projection_columns_even_odd":[len(pe),len(pf6)],
        "negative_momentum_rule":"Bminus=K_B^-T Fplus^T K_F^T, Fminus=-K_F^-T Bplus^T K_B^T",
        "affine_momentum_line_failure":{
            "diagonal_charge":a,"old_boson_quotient_index":i,"old_boson_full_index":bi[i],
            "C_KB_inverse_C_minus_KB_diagonal":str(test),
            "witness_scope":"the paired endpoint data do not admit their affine interpolant"},
        "scope":"actual coordinate paired timelike representation only, no Lorentz-equivariant or polynomial lift claim",
    }


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    for name in ("root","witt","output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    z=seal(a.root,a.witt)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["clifford_charge_pair_state_checks"],z["positive_old_compression_cells"],
          z["full_quotient_even_odd"],flush=True)
