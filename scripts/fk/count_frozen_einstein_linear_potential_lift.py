#!/usr/bin/env python3
"""Count the finite affine source-lift space for the Einstein vector correction test."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from count_frozen_Maxwell_top_packet import RHO, SPIN, VECTOR, ZERO, exterior, plus, tensor
from count_frozen_physical_anchor_packets import WEYL, dimension, dominant, halfcounts, minus, orbit_regular
from count_frozen_universal_membership_covariants import sym


def count(ext_reduction,linear_inventory):
    raw=ext_reduction.read_bytes()
    a=json.loads(raw)
    assert a["ordinary_Ext1_presentation"]["surviving_PBW_and_momentum_degrees"]==[[32,1]]
    expected_raw=linear_inventory.read_bytes()
    expected=next(x for x in json.loads(expected_raw)["cases"] if x["sector"]=="Einstein")
    H=tensor(Counter(VECTOR),Counter(SPIN))-Counter(SPIN)
    V=Counter(VECTOR)
    assert sum(H.values())==320 and sum(V.values())==11
    A=tensor(V,sym(2))
    B=tensor(V,V)
    X={"H":(tensor(H,A),tensor(H,B)),"scale":(A,B)}
    halves=halfcounts()

    @lru_cache(None)
    def ext(r,w):
        if w[0]>r or any((r-x)%2 for x in w):
            return 0
        u=(r-w[0])//2
        v=r-u
        l,t=halves[0][u],halves[1][v]
        if len(l)>len(t):
            l,t=t,l
        return sum(n*t.get(minus(w,y),0) for y,n in l.items())

    @lru_cache(None)
    def ext_irrep(r,w):
        if w[0]>r or w[0]%2!=r%2:
            return 0
        shell=plus(w,RHO)
        grouped=Counter()
        for y,n in WEYL:
            z=dominant(minus(shell,y))
            if z[0]<=r:
                grouped[z]+=n
        m=sum(n*ext(r,z) for z,n in grouped.items() if n)
        assert m>=0
        return m

    @lru_cache(None)
    def poly_times_small(ell,kind,shift):
        if ell<0:
            return {}
        top=plus((2*ell,0,0,0,0),RHO)
        small=X[kind][shift]
        rep=Counter()
        for w,n in small.items():
            x=orbit_regular(plus(w,top))
            if x is not None:
                v,s=x
                rep[minus(v,RHO)]+=s*n
        assert min(rep.values(),default=0)>=0
        rep=+rep
        assert sum(n*dimension(w) for w,n in rep.items())==dimension((2*ell,0,0,0,0))*sum(small.values())
        return rep

    def calc(r,ell,kind):
        # Dual P_h in degree ell is S^2(V) x R_ell minus V x R_(ell-1).
        # All finite Spin(11) irreducibles are self-dual. PBW is paired
        # using the Spin-invariant exterior volume.
        r=min(r,32-r)
        d=[]
        for s in (0,1):
            d.append(sum(n*ext_irrep(r,w) for w,n in poly_times_small(ell-s,kind,s).items()))
        assert d[0]>=d[1]
        return d

    controls=0
    rho=RHO
    for r in (0,1,2):
        E=exterior(SPIN,r)
        for ell in (0,1,2):
            for kind in X:
                total=[]
                for k in (0,1):
                    c=tensor(E,tensor(sym(ell-k)-sym(ell-k-2),X[kind][k]))
                    total.append(sum(s*c[minus(rho,w)] for w,s in WEYL))
                assert total==calc(r,ell,kind)
                controls+=1

    out={}
    for kind,weight in (("H",33),("scale",34)):
        rows=[]
        known={b["PBW_degree"]:b["covariant_inputs"] for b in expected["packets"][kind]["metric"]["bands"]}
        for r in range(weight%2,33,2):
            ell=(weight-r)//2
            assert ell>=1
            free,count=calc(r,ell,kind)
            # Gauge restriction is onto in these grades: the intrinsic
            # Ext cohomology of the scalar row ends after momentum one.
            gauge=sum(n*ext_irrep(min(r,32-r),w)
                      for w,n in poly_times_small(ell+1,kind,1).items())
            assert free-count-gauge==known.get(r,0)
            rows.append(dict(PBW_degree=r,coefficient_degree=ell,
                             unrestricted_potential_covariants=free,divergence_transpose_relations=count,
                             exact_covariants_on_P_h=free-count,gauge_boundary_rank=gauge,
                             freely_variable_after_gauge_value=free-count-gauge))
        out[kind]=dict(weight=r+2*ell,bands=rows,
                       exact_covariants_on_P_h=sum(x["exact_covariants_on_P_h"] for x in rows),
                       gauge_boundary_rank=sum(x["gauge_boundary_rank"] for x in rows),
                       freely_variable_after_gauge_value=sum(x["freely_variable_after_gauge_value"] for x in rows))
    # Explicit extension of every quadratic monomial in a gauge parameter:
    # 2 p_i p_j xi_k = p_i h_jk + p_j h_ik - p_k h_ij on h=g(xi).
    checked=0
    from itertools import combinations_with_replacement
    for i,j in combinations_with_replacement(range(11),2):
        for k in range(11):
            F=Counter()
            for x,y,z,s in ((i,j,k,1),(j,i,k,1),(k,i,j,-1)):
                F[(tuple(sorted((x,y))),z)]+=s
                F[(tuple(sorted((x,z))),y)]+=s
            assert {x:c for x,c in F.items() if c}=={((i,j),k):2}
            checked+=1
    assert checked==726
    top_checks=0
    for a,b in combinations_with_replacement(range(11),2):
        W=Counter()
        for i,k in ((a,b),(b,a)):
            for j in range(11):
                W[(j,i,tuple(sorted((j,k))))]+=1
                W[(j,j,tuple(sorted((i,k))))]+=1
                W[(j,k,tuple(sorted((i,j))))]-=1
        assert {x:c for x,c in W.items() if c}=={(j,j,(a,b)):2 for j in range(11)}
        top_checks+=1
    assert top_checks==66
    assert [(out[k]["exact_covariants_on_P_h"],out[k]["gauge_boundary_rank"],
             out[k]["freely_variable_after_gauge_value"]) for k in ("H","scale")]==[(454,156,298),(6,3,3)]
    return dict(schema="11d-Einstein-linear-affine-potential-lift-space-v1",
                director="ordinary Einstein potentials into the regular frozen source, before quotient",
                potential_dual_character="S^2 V times R_l minus V times R_(l-1)",
                vector_quotient_reduction_sha256=sha256(raw).hexdigest(),
                independent_linear_metric_inventory_sha256=sha256(expected_raw).hexdigest(),
                direct_character_cross_checks=controls,source_carriers=out,
                gauge_boundary_extension_on_all_quadratic_monomials=checked,
                top_metric_equals_multiplier_times_literal_potential_symbolic_checks=top_checks,
                gauge_value_must_equal_actual_top_PBW_Kv=True,
                literal_affine_comparison_run=False,
                negative_result_would_exhaust_source_invisible_quotient=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("ext_reduction",type=Path)
    p.add_argument("linear_inventory",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    z=count(a.ext_reduction,a.linear_inventory)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print({k:d["exact_covariants_on_P_h"] for k,d in z["source_carriers"].items()},flush=True)
