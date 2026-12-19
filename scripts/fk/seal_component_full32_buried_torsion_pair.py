#!/usr/bin/env python3
"""Exact normal-chart control for a nonsplit buried torsion line and Ward pair."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import I, Matrix, Symbol, diag, eye, simplify, zeros

from seal_component_euler_action_signature import sha


def clean(a):
    return a.applyfunc(simplify)


def control():
    s=Symbol("s")
    # A_s on PBW basis 1,x0,x1,x0*x1. The top W slot is odd.
    par=diag(-1,1,1,-1)
    x0=Matrix(((0,s,0,0),(1,0,0,0),(0,0,0,s),(0,0,1,0)))
    x1=Matrix(((0,0,s,0),(0,0,0,-s),(1,0,0,0),(0,-1,0,0)))
    c0=Matrix(((0,s),(1,0)))
    c1=Matrix(((0,-I*s),(I,0)))
    for x,c in ((x0,c0),(x1,c1)):
        assert x*x==s*eye(4) and clean(c*c)==s*eye(2)
        assert x*par+par*x==zeros(4)
    assert x0*x1+x1*x0==zeros(4) and clean(c0*c1+c1*c0)==zeros(2)
    pi=Matrix(((1,0,0,I*s),(0,1,I,0)))
    # Explicit rational section on the active slot.
    j=Matrix(((2,0),(0,1),(0,-I),(0,0)))/2
    assert clean(pi*j)==eye(2)
    assert clean(pi*x0-c0*pi)==zeros(2,4)
    assert clean(pi*x1-c1*pi)==zeros(2,4)
    E=clean(eye(4)-j*pi)
    u0=Matrix((0,-I,1,0))
    phi=Matrix([[0,0,1,0]])
    assert pi*u0==zeros(2,1) and phi*u0==Matrix([[1]])
    F=clean((eye(4)-u0*phi)*E)
    G=F.row_join(s*u0)
    assert clean(pi*G)==zeros(2,5)
    for x in (x0,x1):
        a=clean(phi*x*G)
        assert a.subs(s,0)==zeros(1,5)
    G0=G.subs(s,0)
    assert G0.rank()==1 and G.subs(s,1).rank()==2
    assert G0.row_join(u0).rank()==2
    J=G0.row_join(x0.subs(s,0)).row_join(x1.subs(s,0))
    assert J.row_join(u0).rank()==J.rank()
    assert G0.row_join(x0.subs(s,0)*u0).rank()==1
    assert G0.row_join(x1.subs(s,0)*u0).rank()==1
    # The pullback of a perfect opposite pairing kills the regular lift
    # u0 identically, including every normal derivative.
    wp=diag(-1,1)
    yp=diag(wp,wp)
    B=zeros(2).row_join(wp).col_join(eye(2).row_join(zeros(2)))
    assert B.det()!=0 and B.T==yp*B
    for c in (c0,c1):
        cm=c.subs(s,-s)
        plus=diag(c,-cm.T*wp)
        minus=diag(cm,-c.T*wp)
        assert clean(plus*plus)==s*eye(4) and clean(minus*minus)==-s*eye(4)
        assert clean(minus.T*B+yp*B*plus)==zeros(4)
    read=diag(pi,eye(2))
    K=clean(read.subs(s,-s).T*B*read)
    z=u0.col_join(zeros(2,1))
    assert clean(K*z)==zeros(6,1) and clean(K.diff(s)*z)==zeros(6,1)
    return {"radical_generators":2,"generic_gauge_rank":2,"actual_null_gauge_rank":1,
            "one_even_torsion_line_buried_and_radical_trivial":True,
            "opposite_Ward_pairing_verified":True,
            "regular_null_lift_has_zero_normal_pairing":True}


def seal(flat, crossing, trace):
    a,b,c=(json.loads(p.read_bytes()) for p in (flat,crossing,trace))
    assert b["source_sha256"]["flat_even_simple"]==sha(flat)
    assert c["source_sha256"]["crossing"]==sha(crossing)
    assert b["new_torsion_mode_crossing_rank"]==0
    n=16
    spin_half=128
    rel=(n-1)*spin_half
    W=2*spin_half*rel
    Y=2*W
    assert rel==1920 and W==491520 and Y==983040
    assert b["square_free_old_physical_normal_factors_each"]==128
    return {
        "schema":"11d-normal-chart-buried-one-simple-torsion-pair-control-v1",
        "source_sha256":{k:sha(p) for k,p in (("flat_gate",flat),("crossing",crossing),("previous_trace_test",trace))},
        "degree_one_clifford_relation_twist_dimension":rel,
        "normal_free_paired_quotient_rank_reduced":Y,
        "normal_free_paired_quotient_rank_each_restored_parity":128*Y,
        "actual_specialized_gauge_rank_drop_each_parity":128,
        "null_Euler_kernel_each_parity":128,
        "null_line_parity":"even before restoring the active Clifford factor",
        "normal_wave_crossing_rank_each_parity":0,
        "old_normal_crossing_rank_each_parity":128,
        "compact_polynomial_control":control(),
        "scope":"normalized complex local normal chart with compact little-group action; nonsplit actual gauge torsion and exact opposite Ward quotient pairing; not Lorentz-global, nonzero-residue, or exact old-action lift"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("flat","crossing","trace","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.flat,a.crossing,a.trace)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
