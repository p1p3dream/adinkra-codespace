#!/usr/bin/env python3
"""Exact residual radial quadrature after the full single-plane line is known."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from p05_full32_nonminimal_metric_extreme_radial import P, DIR, residue, sin_cos, solve

ORIG='p05_full32_metric_radial_projector-20261203.json'
SINGLE='p05_full32_nonminimal_metric_single_plane-20261203.json'
ORIG_HASH='5c91538bbaca0a753c64e52951f50ef114bb18e16de14643ac1604cddda282d1'
SINGLE_HASH='3aee6807fd0c364389306b290361228371a225501f4135154579a0d05e3884b6'


def main():
    raw=[(DIR/f).read_bytes() for f in (ORIG,SINGLE)]
    hashes=[sha256(r).hexdigest() for r in raw]
    assert hashes==[ORIG_HASH,SINGLE_HASH]
    original,one=map(json.loads,raw)
    angles=original['nodes_half_angle_tangents']
    ow=list(map(Q,original['weights']))
    xy=[tuple(sin_cos(z)[1] for z in ts) for ts in angles]
    pq=[(1+x*y,(x+y)**2) for x,y in xy]
    delta=[q-p*p for p,q in pq]
    assert all(e==-(1-x*x)*(1-y*y) for e,(x,y) in zip(delta,xy))
    # E(p)=p^4[p^2 M0 + p(2-p) M2 + (2-p)^2 M4]/64.
    denom=64
    ext_basis=lambda p: (p**6/denom,p**5*(2-p)/denom,p**4*(2-p)**2/denom)
    eweights=[sum(w*z for w,z in zip(ow,col)) for col in zip(*(ext_basis(p) for p,q in pq))]
    E=one['physical_polynomial_coefficients_zero_two_four']
    ep=sum(residue(w)*z for w,z in zip(eweights,E))%P
    basis=[(i,j) for i in range(5) for j in range(5-i) if i+2*j>=2]
    assert len(basis)==13
    rows=[[p**i*q**j for i,j in basis] for p,q in pq]
    rhs=[sum(w*d*x for w,d,x in zip(ow,delta,col)) for col in zip(*rows)]
    idx=[]
    piv={}
    for i,(d,row) in enumerate(zip(delta,rows)):
        if not d: continue
        x=list(map(residue,row))
        for j,y in sorted(piv.items()):
            z=x[j]
            x=[(a-z*b)%P for a,b in zip(x,y)]
        j=next((j for j,a in enumerate(x) if a),None)
        if j is None:continue
        piv[j]=[a*pow(x[j],-1,P)%P for a in x]
        idx.append(i)
        if len(idx)==len(basis):break
    assert len(idx)==len(basis)
    w=solve([list(col)+[e] for col,e in zip(zip(*(rows[i] for i in idx)),rhs)])
    assert [sum(a*b for a,b in zip(w,col)) for col in zip(*(rows[i] for i in idx))]==rhs
    raw_angle_factors=[z/delta[i] for z,i in zip(w,idx)]
    fixed=ep
    for v,i in zip(raw_angle_factors,idx):
        e=sum(residue(a)*b for a,b in zip(ext_basis(pq[i][0]),E))%P
        fixed=(fixed-residue(v)*e)%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-two-plane-remainder-v1',
       'bound_receipt_sha256':dict(zip((ORIG,SINGLE),hashes)),
       'remaining_remainder_basis_exponents':basis,
       'one_plane_extension_weights_on_M0_M2_M4':[str(w) for w in eweights],
       'one_plane_extension_projector_value_residue':ep,
       'remaining_node_indices_zero_based':idx,
       'remaining_nodes_half_angle_tangents':[angles[i] for i in idx],
       'weights_on_full_unknown_node_overlaps':[str(v) for v in raw_angle_factors],
       'known_additive_term_mod_65521':fixed,
       'scope':'Thirteen required full-source two-plane averages remain. The finite rule is exact, the known contribution is modular, and no projected full-source scalar has been evaluated.',
    },indent=2))


if __name__=='__main__':
    main()
