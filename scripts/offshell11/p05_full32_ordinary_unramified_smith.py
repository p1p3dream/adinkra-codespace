#!/usr/bin/env python3
"""Exact unit and crossing minors for the ordinary 11D kinetic on the null trait."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from math import gcd
from functools import reduce
from pathlib import Path

import numpy as np
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

from p05_full32_rest_forward import sha


def polynomial_zero(A, G):
    n=len(A)+len(G)-1
    for k in range(n):
        c=sum(a@b for i,a in enumerate(A) for j,b in enumerate(G) if i+j==k)
        assert not c.any()


def chart_gauge():
    D,S=11,32
    h=list(combinations_with_replacement(range(D),2))
    A=list(combinations(range(D),3))
    forms=list(combinations(range(D),2))
    # Twice the covector p for the fixed normal trait.
    ps=[(1,-1)+9*(0,), (1,1)+9*(0,)]
    data=[]
    for p in ps:
        Gm=np.array([[p[i]*int(j==l)+p[j]*int(i==l) for l in range(D)] for i,j in h],dtype=np.int64)
        def wedge(i,j,k,u,v):
            return p[i]*int((j,k)==(u,v))-p[j]*int((i,k)==(u,v))+p[k]*int((i,j)==(u,v))
        Ga=np.array([[wedge(i,j,k,u,v) for u,v in forms] for i,j,k in A],dtype=np.int64)
        Gf=np.kron(np.array(p,dtype=np.int64).reshape(-1,1),np.eye(S,dtype=np.int64))
        data.append((Gm,Ga,Gf))
    remove=[[i for i,k in enumerate(axes) if 0 in k] for axes in (h,A)]+[list(range(S))]
    params=[list(range(D)),[i for i,k in enumerate(forms) if 0 not in k],list(range(S))]
    keep=[list(sorted(set(range(n))-set(ix))) for n,ix in zip((66,165,352),remove)]
    expected=[(11,55),(45,120),(32,320)]
    assert [(len(ix),len(jx)) for ix,jx in zip(remove,keep)]==expected
    return data,remove,params,keep


def Dm(M):
    return DomainMatrix.from_Matrix(M).to_dense()


def det(M):
    return int(Dm(M).det())


def certify_sector(label,A,G,omit,params,keep,unit,zero,scale):
    # Gauge image chart (including the redundant parameters for the 3-form).
    # No extra nonnull constraint is imposed on the field representatives.
    pivot=Matrix(G[0][np.ix_(omit,params)].tolist())
    pivot_det=det(pivot)
    assert pivot_det==(2 if label=="Einstein" else 1)
    for sign in (1,-1):
        coeff_sign=sign if label=="Rarita-Schwinger" else 1
        As=[coeff_sign*M for M in A]
        Gs=[sign*M for M in G]
        assert all(np.array_equal(a,a.T) for a in As)
        polynomial_zero(As,Gs)
        # Left opposite gauge collapses by the same polynomial Noether identity.
        polynomial_zero([m.T for m in As],[-g for g in Gs])

    A0,A1=[Matrix(M[np.ix_(keep,keep)].tolist()) for M in A[:2]]
    # A principal submatrix indexed by independent columns is nonsingular
    # for a symmetric form: those coordinate vectors are a basis modulo rad.
    _,J=Dm(A0).to_field().rref()
    assert len(J)==unit
    C=A0.extract(J,J)
    dc=det(C)
    assert dc
    N=Dm(A0).nullspace().to_Matrix()
    N=Matrix([[
        int(x)//reduce(gcd,(abs(int(y)) for y in N.row(i))) for x in N.row(i)
    ] for i in range(N.rows)])
    assert N.shape==(zero,len(keep)) and A0*N.T==Matrix.zeros(len(keep),zero)
    U=Matrix.hstack(Matrix.eye(len(keep))[:,list(J)],N.T)
    du=det(U)
    assert du
    R=N*A1*N.T
    dr=det(R)
    assert dr
    # Gauge-chart symmetry K_B(-p)=K_B(p), K_F(-p)=-K_F(p)
    # changes only signs of units/crossings. Clear constant factors back out.
    lead_int=Q(dc*dr,du*du)
    lead_phys=lead_int/(scale**len(keep))
    return {
        "sector":label,
        "raw_size":len(omit)+len(keep),
        "actual_gauge_rank":len(omit),
        "gauge_pivot_at_zero_scaled_for_integrality":pivot_det,
        "opposite_gauge_pivot_at_zero_scaled_for_integrality":pivot_det*(-1)**len(omit),
        "spatial_quotient_size":len(keep),
        "unit_principal_columns_in_spatial_order":list(J),
        "unit_principal_minor_det_integral_scale":str(dc),
        "primitive_field_basis_det":str(du),
        "normal_crossing_det_integral_scale":str(dr),
        "normal_crossing_size":zero,
        "elementary_order_histogram":{"0":unit,"1":zero},
        "leading_determinant_coefficient_in_archived_physical_normalization":str(lead_phys),
    }


def build(root):
    docs=root/"docs/11d-offshell-work"
    layouts=json.loads((docs/"P00/legacy-layouts.json").read_text())["formats"]
    e=layouts["EQSUSYP1"]
    path=root/e["path"]
    h=sha(path)
    old=root/"results/component_euler_action_signature_20261129/full32-null-crossing-residue-exact.json"
    archive=json.loads(old.read_text())
    assert h==e["sha256"]==archive["ordinary_action_archive_sha256"]
    with path.open("rb") as f:
        assert f.read(8)==b"EQSUSYP1"
    B=np.memmap(path,dtype="<i2",mode="r",offset=e["arrays"][0]["offset"],shape=(66,232,232))
    E=np.memmap(path,dtype="<i2",mode="r",offset=e["arrays"][1]["offset"],shape=(11,352,352))
    # p=((1+delta)/2,(-1+delta)/2,0,...). These are 4 times raw KB
    # and 2 times raw KF, rather than the normalized component actions.
    idx=list(combinations_with_replacement(range(11),2))
    b0,b01,b1=[B[idx.index(a),:231,:231].astype(np.int64) for a in ((0,0),(0,1),(1,1))]
    even=[b0-b01+b1,2*(b0-b1),b0+b01+b1]
    assert all(not M[:66,66:].any() and not M[66:,:66].any() for M in even)
    odd=[E[0].astype(np.int64)-E[1].astype(np.int64),E[0].astype(np.int64)+E[1].astype(np.int64)]
    sectors=[[M[:66,:66] for M in even],[M[66:,66:] for M in even],odd]
    G,omit,params,keep=chart_gauge()
    data=[certify_sector(name,A,gs,g,p,k,u,z,sc) for name,A,gs,g,p,k,u,z,sc in zip(
        ("Einstein","three-form","Rarita-Schwinger"),sectors,zip(*G),omit,params,keep,
        (11,36,192),(44,84,128),(-16,-8,2)
    )]
    return {
        "schema":"p05-full32-ordinary-unramified-kinetic-smith-v1",
        "scope":"Literal ordinary linearized component kinetic modulo actual gauge on both opposite unramified traits; no off-shell closure.",
        "archive_euler_sha256":h,
        "prior_raw_crossing_receipt_sha256":sha(old),
        "trait":"p=k+delta*l, k=(e0-e1)/2, l=(e0+e1)/2, p^2=-delta; opposite=-p",
        "actual_gauge_chart_pivot_formulas_unscaled":["2*p0^11","p0^45","p0^32"],
        "sectors":data,
        "total_quotient_dimension":sum(d["spatial_quotient_size"] for d in data),
        "total_elementary_order_histogram":{
            str(j):sum(d["elementary_order_histogram"][str(j)] for d in data) for j in range(2)
        },
        "determinant_order_in_delta":sum(d["normal_crossing_size"] for d in data),
    }


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(ap.parse_args().root),indent=2,sort_keys=True))
