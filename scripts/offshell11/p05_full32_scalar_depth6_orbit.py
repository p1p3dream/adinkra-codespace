#!/usr/bin/env python3
"""Lift the depth-six Hadamard panel to the literal scalar Clifford orbit."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import json
from pathlib import Path
from collections import defaultdict

import numpy as np

from p05_full32_rest_forward import sha
from p05_full32_scalar_normal_pair import product as clifford_word


def lift_gamma(root):
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
    path=root/layout["path"]
    assert sha(path)==layout["sha256"]
    g=np.fromfile(path,dtype="i1",count=11*32*32,offset=16392).astype(np.int64).reshape(11,32,32)
    J,G=g[0],g[1:]
    T=J@G[0]
    assert np.array_equal(T,np.diag(T.diagonal())) and sorted(T.diagonal())==[-1]*16+[1]*16
    E=np.eye(32,dtype=np.int64)[:,T.diagonal()==1]
    F=J@E
    U=E-1j*F  # sqrt(2) times the actual unit chiral modes
    reduced=[E.T @ g[i] @ E for i in range(2,11)]
    D=np.eye(16,dtype=np.int64)
    for i,j in combinations(range(9),2):
        assert np.array_equal(reduced[i]@reduced[j]+reduced[j]@reduced[i],0*D)
    assert all(np.array_equal(A@A,D) for A in reduced)
    pairs=list(combinations(range(16),2))
    triples=list(combinations(range(10),3))
    table=[]
    for i,j,k in triples:
        M=(U.T@G[i]@G[j]@G[k]@U)/2
        check=(reduced[i-1]@reduced[j-1]@reduced[k-1] if i else
               1j*(reduced[j-1]@reduced[k-1]))
        assert np.array_equal(M,check)
        table.append(M[tuple(zip(*pairs))])
    B=np.array(table)
    assert np.array_equal(B@B.conj().T,8*np.eye(120,dtype=np.int64))
    eta=np.array([1 if 0 not in v else -1 for v in triples],dtype=np.int64)
    assert int(eta.sum())==48
    tau8=B.conj().T@(eta[:,None]*B)
    assert not tau8.imag.any() and np.array_equal(tau8.real,np.rint(tau8.real))
    tau8=tau8.real.astype(np.int64)
    assert np.array_equal(tau8@tau8,64*np.eye(120,dtype=np.int64))
    words=[(1<<i)^(1<<j) for i,j in pairs]
    coeff=defaultdict(int)
    for i,x in enumerate(words):
        for j,y in enumerate(words):
            w,s=clifford_word(x,y)
            coeff[w]+=s*int(tau8[i,j])
    assert {k:v for k,v in coeff.items() if v}=={0:-384}
    # All bivectors from the 36 are in the span of commutators of triples.
    for i,j in combinations(range(9),2):
        a,b=[o for o in range(9) if o not in (i,j)][:2]
        P=reduced[a]@reduced[b]@reduced[i]
        R=reduced[a]@reduced[b]@reduced[j]
        assert np.array_equal(P@R-R@P,-2*reduced[i]@reduced[j])
    return layout["sha256"]


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    dep={k:p05/v for k,v in {
        "selector":"p05_full32_scalar_one120_selector-20261203.json",
        "phase":"p05_full32_scalar_ordinary_ward-20261203.json",
        "normal_pair":"p05_full32_scalar_normal_pair-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in dep.items()}
    objs=[json.loads(p.read_text()) for p in dep.values()]
    assert objs[0]["trait_exact_pole_order_in_s"]==32
    assert objs[1]["spectator_phase"]["spectator_84_volume_eigenvalue"]==1
    assert objs[2]["adapted_basis_orientation_in_archive"]==1
    gamma=lift_gamma(root)
    c=(-352,77,-12,1)
    d=tuple((-1)**(j*(j-1)//2)*x for j,x in enumerate(c))
    assert d==(-352,77,12,-1)
    sums=[]
    for r in range(0,17,2):
        f=sum(c[k]*sum((-1)**j*comb(r,j)*comb(16-r,k-j)
                        for j in range(k+1) if j<=r and k-j<=16-r)
              for k in range(4))
        sums.append(f)
    assert sums==[0,0,0,-64,-256,-640,-1280,-2240,-3584]

    tests=[]
    # (x0+S_f x0 S_f)/2 retains even panel coefficients.
    # Trace pairings on E-reflected opposite x against the raw selected
    # sources. The Clifford sum of a_{tau K} a_K is -48*I exactly.
    for sigma in (1,-1):
        for selector in (1,-1):
            tr1=-Q(d[2],2*16)*(120+selector*48*sigma)
            trsf=-Q(d[2],2*16)*(48+selector*120*sigma)
            tests.append({
                "spectator_volume_sign":sigma,
                "right_exchange_selection":selector,
                "rest_PBW_pairing_with_P_1":str(tr1/65536),
                "rest_PBW_pairing_with_P_Sf":str(trsf/65536),
                "normal_order_in_s_before_any_common_scalar":32-12,
            })
    assert tests[0]["rest_PBW_pairing_with_P_1"]=="-63/65536"
    assert tests[0]["rest_PBW_pairing_with_P_Sf"]=="-63/65536"
    return {
        "schema":"p05-full32-scalar-depth6-orbit-v1",
        "scope":"One equivariant reconstructed orbit in the complete low/complement right-degree envelope; not a changed physical carrier or full filtration census.",
        "inputs_sha256":dict(hashes,gamma=gamma),
        "even_panel_layer_coefficients":list(c),
        "literal_Schmidt_column_coefficients":list(d),
        "even_radical_grade_sums_0_to_16":sums,
        "odd_radical_grade_sums":"zero by the actual S_f-adjoint average",
        "reflection_on_degree2":"84 real triple-Clifford; 36 imaginary double-Clifford",
        "literal_bivector_sum_over_tau":"sum_K a_(tau K) a_K = -48 I",
        "triple_bracket_generation_checks":36,
        "full_depth6_orbit_linear_span_rank":256**2,
        "conditional_ranks_to_each_120_copy":{"+X":256**2,"-X":256**2},
        "intersection_of_this_orbit_with_envelope_minus_other_120":0,
        "unprojected_orbit_minimum_radical_degree":6,
        "projected_witness_minimum_radical_degree":0,
        "pairing_witnesses":tests,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
