#!/usr/bin/env python3
"""Replay a genuine double preimage and bind the compact swap on the pinned trait."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json

import p05_full32_cartan_literal_radical_class as L
import p05_full32_cartan_opposite_isotropic_pair as P

B,ct,cl=L.B,L.ct,L.cl
O=P.O
H=cl.pc.metric_signs()


def r(i,x):
    y={}
    for (k,u,m),v in x.items():
        if i not in m:
            w=(i,)+m
            y[k,u,tuple(sorted(w))]=v*cl.pc.sign(w)*(-1)**u.bit_count()
    return y


def theta(i,x):
    y={}
    for (k,u,m),v in x.items():
        if i in m:
            j=m.index(i)
            y[k,u,m[:j]+m[j+1:]]=v*(-1)**(u.bit_count()+j)
    return y


def contract(i,x):
    return {(k,u,m):v*H[i] for (k,u,m,e),v in x.items() if e==15-i}


def linear_values(x,n0):
    """Recover every coefficient of a compact equivariant lambda-linear tensor."""
    maps=cl.pc.label_maps()[:8]

    @lru_cache(None)
    def spin(s,u):
        return cl.pc.spinlift(maps[s],u)

    @lru_cache(None)
    def ext(s,m):
        return B.exterior(m,maps[s])

    def act(s,x):
        y=defaultdict(F)
        for (k,u,m,e),v in x.items():
            for a,c in spin(s,u).items():
                y[k,a,m,e]+=v*c
            for a,c in ext(s,m).items():
                y[k,u,a,e]+=v*c
            for a,c in maps[s][e].items():
                y[k,u,m,a]+=v*c
        return B.clean(y)

    vals={n0:x}
    bank=[n0]
    for i in bank:
        for s,m in enumerate(maps):
            for j,c in m[i].items():
                if j not in vals:
                    vals[j]=L.lin([1/F(c)],[act(s,vals[i])])
                    bank.append(j)
    assert len(vals)==16
    for i,x in vals.items():
        for s,m in enumerate(maps):
            assert act(s,x)==L.lin(m[i].values(),[vals[j] for j in m[i]])
    return vals


def double_preimage():
    old=P.S.read('literal_radical_class',P.RAD)
    ar=ct.ARCHIVE.read_bytes()
    fx=L.FIXED.read_bytes()
    assert sha256(ar).hexdigest()==ct.ARCHIVE_SHA
    assert sha256(fx).hexdigest()==L.FIXED_SHA
    archive=json.loads(ar)
    keys=[(r,u,tuple(m)) for r,u,m in archive['probes']]
    coords=json.loads(fx)['reconstruction']['reference_field']
    want={k:F(v) for k,v in zip(keys,coords) if F(v)}
    cols=[L.clean_x(v) for k in range(4) for v in L.coeff_eq(3,k,False)]
    assert len(cols)==47
    X=L.lin(L.solve(cols,want,keys),cols)
    assert X and not ct.diff(X,P.OLD)
    av=[{(k,u,tuple(m)):F(v) for k,u,m,v in a}
        for a in archive['gauge_evaluation_basis']]
    b=L.lin(map(F,old['b_coefficients_in_transported_archived_gauge_basis']),av)
    x=L.lin([1,-1],[X,ct.diff(b,P.OLD)])
    assert x and not ct.diff(x,P.OLD) and not L.spec(3,x)
    assert B.rank(B.matrix([*[ct.diff(v,P.OLD) for v in av],X]),17)==13

    # c has ghost degree one, so pi is the identity on its polynomial
    # coefficient tensor. Reconstruct its value at the gravitational point.
    def stab(p):
        return B.stabilizer_actions(L.gs,B.stabilizer(L.gs,p)[1])
    gg=[stab(p) for p in (ct.POINT,ct.POINT[1:],ct.POINT[:1])]
    uc=[v for k in range(2) for v in L.S.panel(1,k,L.weights,gg)[0]]
    c=L.lin(map(F,old['z_primitive_coefficients_in_cartan_spinor_ghost_one_basis']),uc)
    lifts=[linear_values({k:v for k,v in c.items() if k[0]==a},base)
           for a,base in enumerate((8,0))]
    ca=L.lin([v for i,v in P.OLD],[lifts[int(i<16)][i%16] for i,v in P.OLD])
    assert L.spec(1,ca)==c
    wc=[v for k,n in enumerate((18,15,2)) for v in L.coeff_eq(2,k,True,n)]
    w=L.lin(map(F,old['w_coefficients_in_gravity_value_basis']),wc)
    g=[L.lin([1,1,-1],[contract(i,w),r(i,b),ct.diff(contract(i,ca),P.OLD)])
       for i in range(16)]
    for i,gi in enumerate(g):
        assert not L.spec(2,gi)
        assert ct.diff(gi,P.OLD)==r(i,x)

    # Checking all tensor components at the dense point is essential:
    # two fixed labels alone do not determine a global non-equivariant slice.
    for i in range(16):
        for j in range(i,16):
            assert not L.lin([1,1],[r(i,g[j]),r(j,g[i])])

    a,b=0,15
    G0=L.lin([-1],[theta(a,g[a])])
    G=L.lin([1,1],[G0,theta(b,L.lin([-1,-1],[g[b],r(b,G0)]))])
    xp=L.lin([1,-1],[x,ct.diff(G,P.OLD)])
    z=theta(b,theta(a,xp))
    assert xp and z
    assert not L.lin([1,1],[r(a,G),g[a]])
    assert not L.lin([1,1],[r(b,G),g[b]])
    assert not r(a,xp) and not r(b,xp)
    assert r(a,r(b,z))==xp
    assert L.lin([1,1],[r(a,r(b,z)),ct.diff(G,P.OLD)])==x
    support=lambda v:{'evaluated_terms':len(v),'evaluated_sha256':P.S.digest(v)}
    return {
        'literal_inputs_sha256':P.RAD,'gravitational_point':P.OLD,
        'all_polarized_integrability_components_at_dense_point':136,
        'full_equivariant_gauge_tensors_checked':16,
        'g_a':support(g[a]),'g_b':support(g[b]),
        'G':support(G),'x_prime':support(xp),'z':support(z),
        'identity':'x = ab z + d_J (G,0), with ab z independent of theta0,theta15',
        'm':256,'d':0,
    }


def compact_swap():
    gamma=O.table(1)
    k,ell=gamma[(1,)],O.scale(gamma[(6,)],F(1,2))
    C={(i,31-i):F(cl.gram.C[i]) for i in range(32)}
    bivectors=[v for _,v in sorted(O.table(2).items())]
    maps=cl.pc.label_maps()
    I=O.I

    def lift(m):
        return {(i+s,j+s):F(v) for j,c in enumerate(m) for i,v in c.items()
                for s in (0,16)}

    reps=[]
    for r0 in range(4):
        x,y=lift(maps[r0]),lift(maps[4+r0])
        for t in (x,y):
            assert not O.mul(t,t) and not O.comm(t,k) and not O.comm(t,ell)
            assert not O.add((1,O.mul(O.trans(t),C)),(1,O.mul(C,t)))
            assert L.lin(L.solve(bivectors,t),bivectors)==t
        reps.append(O.mul(O.mul(O.add((1,I),(1,x)),O.add((1,I),(-1,y))),
                          O.add((1,I),(1,x))))
    word=list(range(4))*4
    S=I
    for i in word:
        S=O.mul(S,reps[i])
    signs=(1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1)
    assert S=={(15-i+s,i+s):F(v) for i,v in enumerate(signs) for s in (0,16)}
    assert O.mul(S,S)==I and O.mul(O.mul(O.trans(S),C),S)==C
    assert not O.comm(S,k) and not O.comm(S,ell)
    assert S[15,0]==S[0,15]==1
    transverse=[(w,t) for w,t in sorted(gamma.items()) if w not in ((1,),(6,))]
    signed_transverse=[]
    for w,t in transverse:
        u=O.conj(S,t,S)
        j,=[(labels,sign) for labels,v in transverse for sign in (-1,1)
            if O.scale(v,sign)==u]
        signed_transverse.append([w,*j])
    return {'Chevalley_word_zero_based':word,
            'each_simple_exponential_generator_in_little_bivector_span':True,
            'spinor_column_i_to_15_minus_i_signs_on_both_halves':signs,
            'radical_label_images':{'e0':'e15','e15':'e0'},
            'fixes_k_and_ell':True,'preserves_C':True,
            'transverse_slashed_images':signed_transverse}


def main():
    inputs={
        'opposite_isotropic_pair':'8e1c4ed2068cf47866d97d465f27288b8e210ed5b15909fcfed732ca302fab7c',
        'finite_charge_equivariance':'ff8006352808d149cf51ef7e3b384b7455a826afbd53ff26c8cdd4d8ea4b332d',
        'finite_atlas':'b8b06e7c460bb8ba885a87bd3bbdb70c4b6f0ebc86246fff74fe5820e19342ff',
        'saturated_equation_target':P.SAT,
        'first_normal_naturality':'b76eebe16a834615f2af731dbf91ff4cdf930d6f899cd6300f845e3dde95f0e8',
        'artinian_null_exhaustion':'b00814697d62a4d8ca8acc71121b637d29894bca740450dc447ad4f5167c99e0',
    }
    for name,digest in inputs.items():
        P.S.read(name,digest)
    print(json.dumps({
        'schema':'p05-full32-cartan-ordered-product-obstruction-v1',
        'bound_input_sha256':inputs,
        'literal_compact_swap':compact_swap(),
        'genuine_double_preimage':double_preimage(),
        'opposite_ordered_rank_difference_RankE_minus_RankW':-256,
        'scope':'Actual pinned-trait W and saturated E, ordinary 256-class simple; no assertion for a changed complex or equation target.',
    },indent=2))


if __name__=='__main__':
    main()
