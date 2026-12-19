#!/usr/bin/env python3
"""A smaller exact quadrature for the extreme-top adjoint overlaps."""
from fractions import Fraction as Q
from hashlib import sha256
import json
import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as A

P=65521
DIR=A.ROOT/'docs/11d-offshell-work/P05'
FILES={
 'p05_full32_metric_radial_projector-20261203.json':
  '5c91538bbaca0a753c64e52951f50ef114bb18e16de14643ac1604cddda282d1',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}


def residue(x):
    x=Q(x)
    return x.numerator*pow(x.denominator,-1,P)%P


def sin_cos(t):
    t=Q(t)
    return 2*t/(1+t*t),(1-t*t)/(1+t*t)


def solve(mat):
    n=len(mat)
    for i in range(n):
        j=next(j for j in range(i,n) if mat[j][i])
        mat[i],mat[j]=mat[j],mat[i]
        a=mat[i][i]
        mat[i]=[x/a for x in mat[i]]
        for j in range(n):
            if j!=i and mat[j][i]:
                a=mat[j][i]
                mat[j]=[x-a*y for x,y in zip(mat[j],mat[i])]
    return [row[-1] for row in mat]


def main():
    got={}
    for f,h in FILES.items():
        b=(DIR/f).read_bytes()
        assert sha256(b).hexdigest()==h
        got[f]=json.loads(b)
    orig,control=got.values()
    name='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    assert sha256((A.R/name/fname).read_bytes()).hexdigest()==A.BINDS[f'{name}/{fname}']
    G=A.load(name,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    # Actual compact spin lift at theta=pi in plane (0,2) is i G0 G2.
    # Its global phase does not affect the half-exchange check.
    gpi=G[0]@G[2]
    assert not gpi[:16,:16].any() and not gpi[16:,16:].any()
    assert np.array_equal(gpi.T@gpi,np.eye(32,dtype=np.int64))
    assert np.array_equal((G[0]@G[1]).diagonal(),np.array([-1]*16+[1]*16))

    weights=list(map(Q,orig['weights']))
    raw=[]
    for t,h in orig['nodes_half_angle_tangents']:
        st,ct=sin_cos(t);sh,ch=sin_cos(h)
        assert st*st+ct*ct==sh*sh+ch*ch==1
        z=st*st+sh*sh
        raw.append((1+ct*ch,(ct+ch)**2,z))
    # Exact finite-angle control uses genuinely H-averaged metric payload,
    # not a point evaluation treated as an invariant bra.
    btrace,bperp=control['explicit_control_contractions_by_power_and_seed'][0]
    con=[2*z*btrace+(1-Q(11,18)*z)*bperp for p,q,z in raw]
    assert sum(w*f for w,f in zip(weights,con))==bperp
    assert sum(w*btrace for w in weights)==btrace
    assert sum(w*z for w,(_,_,z) in zip(weights,raw))==0

    # p=1+det U has local order 2, q=(cos theta_1+cos theta_2)^2 has
    # local order 4 at (pi,0). Extreme-adjoint overlaps vanish to order 8.
    basis=[(i,j) for i in range(7) for j in range(7-i) if i+2*j>=4]
    assert len(basis)==22
    rows=[[p**i*q**j for i,j in basis] for p,q,_ in raw]
    target=[sum(w*x for w,x in zip(weights,col)) for col in zip(*rows)]
    idrow=[Q(2**i*4**j) for i,j in basis]
    c1row=[Q(18*i*2**(i-1)*4**j if i else 0)
           +Q(72*j*2**i*4**(j-1) if j else 0) for i,j in basis]
    mix=[idrow,c1row]+rows
    piv={}
    keep=[]
    for ix,row in enumerate(mix):
        u=list(map(residue,row))
        for j,v in sorted(piv.items()):
            a=u[j]
            u=[(x-a*y)%P for x,y in zip(u,v)]
        j=next((j for j,a in enumerate(u) if a),None)
        if j is not None:
            piv[j]=[x*pow(u[j],-1,P)%P for x in u]
            keep.append(ix)
    assert len(keep)==len(basis)
    assert keep[:2]==[0,1]
    selected=[mix[i] for i in keep]
    wr=solve([list(col)+[t] for col,t in zip(zip(*selected),target)])
    assert [sum(w*x for w,x in zip(wr,col)) for col in zip(*selected)]==target
    picked_nodes=[i-2 for i in keep[2:]]
    assert len(picked_nodes)==20 and 0 not in picked_nodes
    known=control['whole_residual_contractions_finite_comparison_normalized']
    partial=sum(residue(z)*x for z,x in zip(wr[:2],known))%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-extreme-radial-v1',
       'bound_receipt_sha256':FILES,
       'prime':P,
       'full_projector_finite_angle_controls_raw':[btrace,bperp],
       'finite_angle_raw_control_residues':list(map(residue,con)),
       'extreme_overlap_at_orientation_reversal':0,
       'extreme_overlap_vanishing_order_floor':8,
       'adapted_polynomial_basis_exponents':basis,
       'identity_and_first_Casimir_weights':[str(x) for x in wr[:2]],
       'known_partial_sum_finite_comparison_residue':partial,
       'node_indices_zero_based':picked_nodes,
       'remaining_nodes_half_angle_tangents':[orig['nodes_half_angle_tangents'][i] for i in picked_nodes],
       'remaining_extreme_weights':[str(x) for x in wr[2:]],
       'scope':'Exact restricted quadrature and allowed finite-angle controls. Does not compute the nontrivial full-residual overlaps or their projected scalar.',
    },indent=2))


if __name__=='__main__':
    main()
