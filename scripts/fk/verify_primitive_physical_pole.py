#!/usr/bin/env python3
"""The null physical overlap and the residue of the timelike primitive split."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy, echelon
from solve_descendant_reduced_null_module import psi_embedding
from solve_trace_compensated_null_joint import clifford
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import scaled, slash, unit, wedge


def cut(v,t):
    out={}
    for (mask,s),x in v.items():
        if mask & 1:
            if mask & 2:
                continue
            mask^=3
            x*=-t
        add(out,(mask,s),x)
    return out


def analyze(data,cl,physical,ranks):
    g=cl["gamma_columns"]
    W=lambda v:clifford(g,v,True)
    T=lambda v:clifford(g,v,False)
    p=(Q(1),Q(1))+(Q(0),)*9
    n=(Q(-1,2),Q(1,2))+(Q(0),)*9
    N=lambda v:slash(g,n,v)
    tt=lambda v:T(T(v))
    labels,maps=psi_embedding(data,physical)
    basis=[{} for _ in labels]
    for k,row in enumerate(maps):
        a,s=divmod(k,32)
        for j,x in row.items():
            add(basis[j],(1<<(a+1),s),x)
    projected_physical=[]
    i=(Q(0),Q(0),Q(1))+(Q(0),)*8
    for psi in basis:
        assert not T(psi) and not slash(g,p,psi) and not wedge(p,psi,True) and not wedge(n,psi,True)
        target=W(W(psi))
        b=scaled(W(N(psi)),-8)
        axpy(b,wedge(n,psi),56)
        candidate=dict(target)
        axpy(candidate,wedge(p,b),-1)
        assert not T(candidate) and cut(candidate,1)==cut(target,1)
        projected_physical.append(cut(target,1))
        # The vector part of a doubled null rotation vanishes modulo p
        # on transverse indices. Its spin part Gamma_i slash(p) kills
        # this physical vector but sends the following preimage to it.
        saved=scaled(N(slash(g,i,psi)),Q(1,2))
        assert slash(g,i,slash(g,p,saved))==psi
        assert not slash(g,i,slash(g,p,psi))
    image_rank=len(echelon(projected_physical))
    assert image_rank==128==ranks["ranks_and_intersections"]["null"]["P0_intersect_W2"]

    def divided(omega,t):
        """q times the rational transverse extraction of psi mod p."""
        mom=(Q(1),t)+(Q(0),)*9
        q=t*t-1
        a=scaled(omega,q)
        axpy(a,wedge(mom,wedge(mom,omega,True)),-1)
        torsion=tt(a)
        result=scaled(torsion,Q(1,112))
        axpy(result,W(T(torsion)),Q(-1,1512))
        return cut(result,t)

    # Independently check that the rational extraction is the left inverse
    # on the entire physical W^2 band at two nonnull points.
    checks=0
    for t in (Q(0),Q(2)):
        for a in range(11):
            for s in range(32):
                psi=unit(1<<a,s)
                assert divided(W(W(psi)),t)==scaled(cut(psi,t),t*t-1)
                checks+=1
    # q=0 gives the exact residue. Use all 3840 quotient basis columns.
    image=[]
    for f in combinations(range(1,11),3):
        mask=sum(1<<a for a in f)
        for s in range(32):
            val=divided(unit(mask,s),Q(1))
            if val:
                image.append(val)
    residue_basis=echelon(image)
    assert residue_basis
    physical_rank_psi=len(echelon(basis))
    joined_rank=len(echelon([*basis,*residue_basis.values()]))
    residue_span_is_physical=(joined_rank==physical_rank_psi)
    return {
        "schema":"11d-primitive-physical-null-overlap-and-pole-v1",
        "physical_basis_columns_with_explicit_primitive_representative":len(basis),
        "projected_P0_and_W2_intersection_equals_physical_Rarita":True,
        "representative_formula":"W^2 psi - p wedge (-8 W slash(n) psi + 56 n wedge psi)",
        "reference_null_momentum":[1,1],"normalized_null_partner":["-1/2","1/2"],
        "nonnull_extraction_W2_left_inverse_checks":checks,
        "pole_numerator_columns_checked":3840,
        "pole_order":1,"pole_image_rank":len(residue_basis),
        "pole_image_contained_in_physical_Rarita":residue_span_is_physical,
        "pole_image_joined_with_physical_Rarita_rank":joined_rank,
        "physical_Rarita_has_no_null_rotation_equivariant_retraction":True,
        "physical_basis_columns_in_fixed_null_rotation_image_and_kernel":128,
        "scope":"Canonical off-null extraction by discarding only primitive U3. No claim for independent source-selected auxiliary terms or the full frozen geometric K.",
    }


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","ranks","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    files=[a.descendant,a.clifford,a.physical,a.ranks]
    data,cl,phys,ranks=(json.loads(f.read_bytes()) for f in files)
    assert phys["fixture_sha256"]==sha(files[0]) and ranks["source_sha256"]==sha(files[1])
    result=analyze(data,cl,phys,ranks)
    result["sha256"]={f.name:sha(f) for f in files}
    a.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    main()
