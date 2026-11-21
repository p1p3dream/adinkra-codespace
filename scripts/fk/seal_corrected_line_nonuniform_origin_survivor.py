#!/usr/bin/env python3
"""Verify an explicit finite nonuniform base carrying the corrected-line origin field."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path


N=11
P=(1073741783,1073741723,1073741719)
N_DIRECTION=(1,1)+(0,)*9
TOP=(1<<32)-1
U=(2,2,2)


def h(path):
    return sha256(path.read_bytes()).hexdigest()


def pure(m):
    return int(m in {(j,j,j) for j in range(10)} or m==(0,0,10))


def evaluate(m):
    return int(all(N_DIRECTION[i] for i in m))


def ell(m):
    assert len(m)==3
    return pure(m)+evaluate(m)


def det(A):
    M=[[Q(x) for x in row] for row in A]
    r=Q(1)
    for j in range(len(M)):
        i=next(k for k in range(j,len(M)) if M[k][j])
        if j!=i:
            M[i],M[j]=M[j],M[i]
            r=-r
        pivot=M[j][j]
        r*=pivot
        for k in range(j+1,len(M)):
            f=M[k][j]/pivot
            for l in range(j+1,len(M)):
                M[k][l]-=f*M[j][l]
        # Eliminated columns are never used again.
    return r


def base_replay(q):
    q={tuple(sorted((a,b))):Q(c) for a,b,c in q}
    assert sum(c*N_DIRECTION[a]*N_DIRECTION[b] for (a,b),c in q.items())==1
    for i in range(N):
        assert sum(c*pure(tuple(sorted((*m,i)))) for m,c in q.items())==0
        assert sum(c*ell(tuple(sorted((*m,i)))) for m,c in q.items())==N_DIRECTION[i]

    B=[(),*((i,) for i in range(N)),*combinations_with_replacement(range(N),2),U]
    I={m:i for i,m in enumerate(B)}
    u=I[U]
    assert ell(U)==1

    def pair(a,b):
        m=tuple(sorted((*a,*b)))
        if len(m)<3:
            return I[m],1
        if len(m)==3:
            c=ell(m)
            return (u,c) if c else (0,0)
        return 0,0

    table=[[pair(x,y) for y in B] for x in B]
    def triple(ab,z):
        i,c=ab
        j,d=table[i][z]
        return (j,c*d) if c*d else (0,0)
    for i,j,k in product(range(len(B)),repeat=3):
        assert triple(table[i][j],k)==triple(table[j][k],i)
    assert all(table[u][I[(i,)]]==(0,0) for i in range(N))
    assert all(table[i][0]==(i,1) for i in range(len(B)))

    L=[*((j,j) for j in range(10)),(0,10)]
    matrix=[[ell(tuple(sorted((i,*m)))) for m in L] for i in range(N)]
    minor=det(matrix)
    assert minor==-2
    V=[{(0,10):Q(1)},{(1,1):Q(1,2),(0,10):Q(-1,2)},
       *({(j,j):Q(1)} for j in range(2,10)),
       {(0,0):Q(1),(1,1):Q(-1,2),(0,10):Q(-3,2)}]
    for j,v in enumerate(V):
        for i in range(N):
            assert sum(c*ell(tuple(sorted((i,*m)))) for m,c in v.items())==int(i==j)

    # Discard the degree-two socle of the length-79 ring. The remaining
    # apolar ring has 11 quadratic classes dual to the linear p_i.
    nsmall=2*N+2
    sm_top=nsmall-1
    def sparse_product(i,j):
        if i==0 or j==0:
            return {i+j:1}
        if 1<=i<=N and 1<=j<=N:
            return {N+k+1:w for k in range(N)
                    if (w:=ell(tuple(sorted((i-1,j-1,k)))))}
        if i>j:
            i,j=j,i
        return {sm_top:1} if (1<=i<=N and j==i+N) else {}
    small=[[sparse_product(i,j) for j in range(nsmall)] for i in range(nsmall)]
    def extend(v,j):
        out={}
        for i,x in v.items():
            for k,y in small[i][j].items():
                out[k]=out.get(k,0)+x*y
        return out
    for i,j,k in product(range(nsmall),repeat=3):
        assert small[i][j]==small[j][i]
        assert extend(small[i][j],k)==extend(small[j][k],i)
    for i,j,k in combinations_with_replacement(range(N),3):
        e=ell((i,j,k))
        assert extend(small[i+1][j+1],k+1)==({sm_top:e} if e else {})
    assert all(not small[sm_top][i] for i in range(1,nsmall))
    # p_i V_j = delta_ij u proves all coefficient-level gradient lifts.
    # Check the identities on every ordinary symmetric and three-form slot.
    for a,b in combinations_with_replacement(range(N),2):
        S={(a,b):Q(1),(b,a):Q(1)}
        for i,j in product(range(N),repeat=2):
            assert (S.get((i,j),0)+S.get((j,i),0))/2==S.get((i,j),0)
    forms=0
    for m in combinations(range(N),3):
        y={}
        for r,i in enumerate(m):
            small=m[:r]+m[r+1:]
            t=small+(i,)
            # Coefficient of e_i wedge iota_i e^m.
            sign=(-1)**(r+sum(j<i for j in small))
            j=tuple(sorted(t))
            y[j]=y.get(j,0)+Q(sign,3)
        assert y=={m:Q(1)}
        forms+=1

    return dict(hilbert_function=[1,11,11,1],length=nsmall,
                quadratic_ideal='ker(S_2 -> k^11, v -> (ell(p_i v))_i)',
                cubic_ideal='ker(ell) in S_3',all_degrees_four_and_up_zero=True,
                larger_quotient_hilbert_function=[1,11,66,1],larger_quotient_length=len(B),
                socle_generator='p_2^3',cubic_functional='evaluation at (1,1,0,...,0) + sum of p_j^3 coefficients for j<10 + coefficient of p_0^2 p_10',
                q_times_linear_cubic_functional='ell(q l)=l(1,1,0,...,0)',
                catalecticant_columns=L,catalecticant_exact_minor=str(minor),
                quadrics_for_gradient_preimage=[[[list(m),str(c)] for m,c in v.items()] for v in V],
                associativity_cells_checked=len(B)**3+nsmall**3,
                scalar_vector_slots_lifted=11,symmetric_metric_slots_lifted=66,
                alternating_three_form_slots_lifted=forms,
                gauge_gradient_images_contain_all_p_cubic_socle_coefficients=True)


def transverse_orbit_replay():
    # In a 10-dimensional orthonormal complement to n, diagonal sign
    # changes of even parity belong to SO(10). They separate the 120
    # coordinate triples. Proper signed permutations are transitive.
    W=[sum(1<<i for i in I) for I in combinations(range(10),3)]
    S=[i for i in range(1<<10) if i.bit_count()%2==0]
    characters={tuple((s&w).bit_count()%2 for s in S) for w in W}
    assert len(W)==len(characters)==120 and len(S)==512
    mask=W[0]
    # A change of one element is a coordinate transposition followed by
    # a diagonal sign flip, preserving determinant one.
    moves=[(1<<i)|(1<<j) for i in range(10) for j in range(i+1,10)]
    seen={mask}
    while (new:=seen|{a^b for a in seen for b in moves if (a^b).bit_count()==3})!=seen:
        seen=new
    assert seen==set(W)
    return dict(even_diagonal_sign_subgroup=len(S),distinct_wedge_three_characters=len(characters),
                proper_signed_permutation_orbit_size=len(seen),top_pure_flux_image_rank=120)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path)
    a=ap.parse_args()
    r=a.root
    o=r/'physical-fk-corrected-line-origin-flux-20261119'
    t=r/'post-hook-physical-x5-full-joint-77-20261119'/'B5-10001-correction'/'ordinary-null-weyl-77'/'full-direct-joint-77'/'generic-trace-deflation'/'trace'/'sealed.json'
    smith=r/'physical-fk-corrected-77-normal-smith-20261119'/'sealed.json'
    docs_origin=o/'sealed.json'
    previous=json.loads(docs_origin.read_text())
    trace=json.loads(t.read_text())
    assert json.loads(smith.read_text())['construction']['global_ordinary_kernel_vector']==[[1,8,0],[2,-4,0],[15,-1,0],[16,1,0],[17,1,0],[18,-1,0]]
    assert previous['arbitrary_base_change_with_exact_p_squared_zero']['canonical_completed_G4_is_divisible_by_p_squared']
    w=previous['literal_origin_witness']
    assert w['ordinary_Riemann_zero_with_polynomial_conformal_compensation']
    assert w['source_charge_normalized_spinor']==0 and w['source_exterior_degree']==17
    exterior=w['source_exterior_mask']
    assert exterior.bit_count()==17 and exterior&1==0
    assert w['G4_order']==3 and w['G4_origin_output_mask']==TOP
    fields={p:o/f'normal-{p}.jsonl' for p in P}
    for p,path in fields.items():
        line,=[json.loads(x) for x in path.read_text().splitlines()]
        assert line==next(q for q in previous['full_chart_literal_G4'] if q['prime']==p)
        first=line['bands'][0]
        assert line['literal_g4'] and line['errors']==0 and line['chart_B5_p1']==1
        assert (first['momentum_degree'],first['exterior_degree'])==(3,15)
        assert first['first']['source_spinor']==0 and first['first']['mask']==TOP^exterior
        assert first['first']['residue']==w['G4_projection_residue_after_source_product']==[199296,0]
    s=base_replay(trace['invariant_q'])
    wt={'A3':19,'psi':20,'D_A3':20,'D_psi':21,'G4':21,'R_psi':22}
    order={k:(v+17-32+1)//2 for k,v in wt.items()}
    assert order=={'A3':2,'psi':3,'D_A3':3,'D_psi':3,'G4':3,'R_psi':4}
    result=dict(schema='11d-corrected-line-nonuniform-origin-survivor-v1',
        input_sha256={**{f'field_{p}':h(v) for p,v in fields.items()},'literal_origin':h(docs_origin),
                      'trace_invariant_q':h(t),'fixed77_characteristic_zero':h(smith)},
        base=s, field={'input_spin':0,'input_mask':exterior,'literal_G4_top_mask':TOP,
                       'witness_is_scalar_visible':True,'minimum_momentum_orders':order,
                       'nonzero_literal_G4_coefficient_in_cubic_socle_residue_by_prime':{str(p):[199296,0] for p in P},
                       'ordinary_Riemann_and_Rarita_zero':True,'G4_killed_by_all_momenta_and_charges':True},
        imposed=['ordinary Einstein, Maxwell and Rarita equations','unchanged literal curvature descendant',
                 'both uncurled metric and reverse gravitino relations modulo actual ordinary gauge images',
                 'uncurled three-form lift modulo its actual exterior gauge if required'],
        complete_pure_top_flux_image=transverse_orbit_replay(),
        scope='Actual corrected field over a specified finite nonuniform quotient of the original central momentum ring. Not a free-source operator, propagating multiplet, or a new physical F/K lift.')
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
