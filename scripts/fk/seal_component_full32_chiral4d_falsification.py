#!/usr/bin/env python3
"""Independent strict 4D chiral kinetic, residue and reducible-direction control."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, expand, simplify, zeros

from seal_component_euler_action_signature import sha


def odd_maps(n):
    N=1<<n
    C=[zeros(N) for _ in range(n)]
    W=[zeros(N) for _ in range(n)]
    for m in range(N):
        for j in range(n):
            bit=1<<j
            (C if m&bit else W)[j][m^bit,m]=(-1)**((m&(bit-1)).bit_count())
    return C,W


def exterior(a,b):
    if a&b:
        return 0,0
    sign=(-1)**sum(i>j for i in range(4) if a&(1<<i) for j in range(4) if b&(1<<j))
    return a|b,sign


def cross(p):
    x={((1<<a)|(1<<(2+b))):-p[a,b] for a in range(2) for b in range(2)}
    e={0:1,**x}
    for a,u in x.items():
        for b,v in x.items():
            k,sign=exterior(a,b)
            if sign:
                e[k]=e.get(k,0)+sign*u*v/2
    B=zeros(4)
    for i in range(4):
        for j in range(4):
            mask,sign=exterior(i<<2,j)
            k=((1<<4)-1)^mask
            _,sgn=exterior(mask,k)
            B[i,j]=expand(sign*sgn*e.get(k,0))
    return B


def charges(p):
    C,W=odd_maps(2)
    return [diag(C[a],sum((p[a,b]*W[b] for b in range(2)),zeros(4))) for a in range(2)]+[
        diag(sum((p[a,b]*W[a] for a in range(2)),zeros(4)),C[b]) for b in range(2)]


def strict_chiral():
    x,h,j,y=[Symbol(k) for k in ("p11","p12","p21","p22")]
    p=Matrix(((x,h),(j,y)))
    P4=diag(1,-1,-1,1)
    P=diag(P4,P4)
    half=cross(p)
    K=zeros(4).row_join(P4*cross(-p).T).col_join(half.row_join(zeros(4)))
    minus=zeros(4).row_join(P4*cross(p).T).col_join(cross(-p).row_join(zeros(4)))
    assert minus.T==P*K
    Q,Qm=charges(p),charges(-p)
    for a in range(4):
        assert Q[a]*P+P*Q[a]==zeros(8)
        assert (Qm[a].T*K+P*K*Q[a]).applyfunc(expand)==zeros(8)
        for b in range(4):
            tr=p[a,b-2] if a<2<=b else (p[b,a-2] if b<2<=a else 0)
            assert (Q[a]*Q[b]+Q[b]*Q[a]).applyfunc(expand)==tr*eye(8)
    assert simplify(half[0,0]+p.det())==0 and half[3,3]==1
    assert simplify(K.det()-p.det()**4)==0
    s=Symbol("s")
    norm={x:1,h:0,j:0,y:s}
    tmp=K.subs(norm)
    K0=tmp.subs(s,0)
    Pidx=[[0,3,4,7],[1,2,5,6]]
    crossing=[]
    for ix in Pidx:
        sub=K0.extract(ix,ix)
        left=Matrix.hstack(*sub.T.nullspace())
        right=Matrix.hstack(*sub.nullspace())
        assert sub.rank()==2
        form=left.T*tmp.diff(s).subs(s,0).extract(ix,ix)*right
        assert form.rank()==2
        crossing.append(form.rank())
    q0=[M.subs(norm).subs(s,0) for M in Q]
    ker=Matrix.hstack(*K0.nullspace())
    assert q0[1]*ker==q0[3]*ker==zeros(8,4)
    # Polynomial family has irreducible active algebra of size two.
    # The two radical actions factor on the last exterior slot.
    assert q0[1].extract(range(4),range(4)).rank()==2
    assert q0[3].extract(range(4),range(4)).rank()==0
    assert q0[1].extract(range(4,8),range(4,8)).rank()==0
    assert q0[3].extract(range(4,8),range(4,8)).rank()==2
    return {"field_dimensions_even_odd":[4,4],"actual_gauge_rank":0,
            "general_exact_paired_Ward_and_strict_Clifford":True,
            "determinant_order_at_rank_one_momentum":4,
            "physical_kernel_and_crossing_even_odd":crossing,
            "active_simple_dimension":2,"radical_rank":2,
            "radical_actions_kill_actual_Euler_kernel":True,
            "directional_quadric_points":["[1:0]","[0:1]"],
            "chiral_and_antichiral_each_directional_length":1,
            "physical_total_in_active_simple_units":2}


def seal(flat,graded,old,infinite):
    a,b,c=(json.loads(p.read_bytes()) for p in (flat,graded,old))
    assert a["ordinary_regular_old_readout_torsion_case_excluded"]
    assert b["source_sha256"]["old_flat_gate"]==sha(flat)
    assert c["regular_field_torsion_on_punctured_normal_charts"]==0
    return {
        "schema":"11d-falsification-addendum-strict-four-dimensional-chiral-v1",
        "source_sha256":{k:sha(p) for k,p in (("flat_gate",flat),("graded_gate",graded),
                        ("old_boundary",old),("infinite_probe_gate",infinite))},
        "strict_4d_complexified_free_chiral_control":strict_chiral(),
        "distinguishing_failed_assumption_for_a_per_direction_parity_transfer":"irreducibility of the directional quadric; the two local lengths need not agree",
        "scope":"independent lower-dimensional strict control and scoped 11D falsification addendum; no failure of the 11D theorem and no new off-shell completion"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("flat","graded","old","infinite","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.flat,a.graded,a.old,a.infinite)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
