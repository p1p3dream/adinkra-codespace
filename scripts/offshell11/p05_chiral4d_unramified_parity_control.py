#!/usr/bin/env python3
"""Unramified determinant parity control from the archived strict 4D chiral pair."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

from sympy import Matrix, I, Symbol, diag, eye, expand, simplify, zeros

from p05_full32_rest_forward import sha

root0=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root0/"scripts/fk"))
from seal_component_full32_chiral4d_falsification import charges,cross


def reduce(M):
    return M.applyfunc(simplify)


def build(root):
    d=Symbol("delta",real=True)
    p=diag(1,d)
    P4=diag(1,-1,-1,1)
    P=diag(P4,P4)
    Z=zeros(4)
    def kin(p):
        return Z.row_join(P4*cross(-p).T).col_join(cross(p).row_join(Z))
    K,Km=kin(p),kin(-p)
    Q,Qm=charges(p),charges(-p)
    assert cross(p)==diag(-d,-d,-1,1)
    assert Km.T==P*K
    assert K.det()==d**4
    gram=Matrix([[0,0,1,0],[0,0,0,d],[1,0,0,0],[0,d,0,0]])
    for a in range(4):
        assert Q[a]*P+P*Q[a]==zeros(8)
        assert (Qm[a].T*K+P*K*Q[a]).applyfunc(expand)==zeros(8)
        for b in range(4):
            assert Q[a]*Q[b]+Q[b]*Q[a]==gram[a,b]*eye(8)
    # Genuine Spin(4,C)=SL2 x SL2 element on this normal chart.
    D=diag(I,-I)
    assert D.det()==1 and D*p*D.T==-p
    U4=diag(1,-I,I,1)  # wedge of the inverse theta spin transformation
    U=diag(U4,U4)
    assert U*U==P
    assert U.T*Km*U==K
    for a,u in enumerate((I,-I,I,-I)):
        assert U*Q[a]*U.inv()==u*Qm[a]

    # The ordinary realification on the real Hermitian diagonal slice:
    # conjugation plus exchange of the chiral and antichiral field slots.
    S=Z.row_join(eye(4)).col_join(eye(4).row_join(Z))
    assert S*S==eye(8) and S*K.conjugate()*S==K
    assert S*U.conjugate()*S==U.inv()
    for a in range(4):
        assert S*Q[a].conjugate()*S==Q[(a+2)%4]
    normal=[]
    for axes in ([0,3,4,7],[1,2,5,6]):
        Kp=K.extract(axes,axes)
        K0=Kp.subs(d,0)
        R=Matrix.hstack(*K0.nullspace())
        L=Matrix.hstack(*K0.T.nullspace())
        assert K0.rank()==2
        cross0=L.T*Kp.diff(d).subs(d,0)*R
        assert cross0==Matrix([[0,-1],[-1,0]])
        normal.append(dict(unit_rank=K0.rank(),normal_crossing_rank=cross0.rank(),
                           normal_crossing_det=int(cross0.det())))
    R=Matrix.hstack(*K.subs(d,0).nullspace())
    assert Q[1].subs(d,0)*R==Q[3].subs(d,0)*R==zeros(8,4)

    # A perfect complex opposite-paired reference on this trait. The extra
    # chiral vacuum weight is integral unramified but need not be real.
    V=diag(1/d,1/d,1,1,1,1,1,1)
    assert U*V==V*U
    for x in Q+Qm:
        assert all(z.is_polynomial(d) for z in reduce(V.inv()*x*V))
    Kref=reduce(V.T*K*V)
    Kmref=reduce(V.T*Km*V)
    assert Kref.det()==1 and U.T*Kmref*U==Kref
    assert (K.extract(range(4),range(4))).is_zero_matrix
    assert cross(p).det()==-d*d
    old=root/"results/component_euler_action_signature_20261129/full32-chiral4d-falsification-exact.json"
    r=json.loads(old.read_text())["strict_4d_complexified_free_chiral_control"]
    assert r["active_simple_dimension"]==2 and r["physical_kernel_and_crossing_even_odd"]==[2,2]
    p05=root/"docs/11d-offshell-work/P05"
    return {
        "schema":"p05-4d-chiral-unramified-parity-positive-control-v1",
        "scope":"Archived complexified 4D chiral and antichiral finite free multiplet, including the auxiliary; real conjugacy verified on the Hermitian normal trait.",
        "input_receipt_sha256":sha(old),
        "opposite_lattice_test_sha256":sha(p05/"p05_full32_scalar_stable_lattice_parity-20261203.json"),
        "input_polynomial_checker_sha256":sha(root/"scripts/fk/seal_component_full32_chiral4d_falsification.py"),
        "trait":"p=diag(1,delta), det(p)=delta, opposite=-p",
        "actual_gauge_rank":0,
        "active_simple_size":2,
        "opposite_spin_factors":"D=diag(i,-i) on both SL2 factors, raw fields wedge(D^-1), its square is parity",
        "majorana_realification_on_trait":"exchange chiral and antichiral, then coefficient conjugation",
        "normal_minors_by_field_parity":normal,
        "auxiliary_unit_count_total":2,
        "elementary_orders_by_field_parity":[[0,0,1,1],[0,0,1,1]],
        "determinant_order":4,
        "perfect_complex_trait_reference":"enlarge chiral radical-empty coordinates by delta^-1 at both signs",
        "ordinary_indices_relative_to_reference_plus_minus":[-2,-2],
        "paired_determinant_shift_modulus":4,
        "single_chiral_same_sector_action_rank":0,
        "one_cross_block_det_order_two_not_a_complete_real_opposite_pair":2,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=root0)
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
