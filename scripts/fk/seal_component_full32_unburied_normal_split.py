#!/usr/bin/env python3
"""Local ordinary torsion splitting test and an exact polynomial shear control."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, Symbol, eye, zeros

from seal_component_euler_action_signature import sha


def control():
    s=Symbol("s")
    a,b,c,d=[eye(4)[:,j] for j in range(4)]
    Q0=Matrix.hstack(s*b,a,d,s*c)
    S=eye(4)+(2+s)*c*a.T
    Q=(S*Q0*S.inv()).applyfunc(lambda z:z.expand())
    G=Matrix.hstack(s*c,d)
    assert (Q*Q).applyfunc(lambda z:z.expand())==s*eye(4)
    assert Q*G==G*Matrix(((0,1),(s,0)))
    assert G.subs(s,1).rank()==2 and G.subs(s,0).rank()==1
    assert Q.subs(s,0)*b==a+2*c
    # Maps to the central reduced-shell torsion module are taken modulo s.
    rho=c.T-2*a.T
    assert (rho*G).subs(s,0)==zeros(1,2)
    assert (rho*Q).subs(s,0)==zeros(1,4) and rho*c==Matrix([[1]])
    lifted=Matrix.hstack(S*a,S*b)
    free=Matrix(((0,1),(s,0)))
    assert (Q*lifted-lifted*free).applyfunc(lambda z:z.expand())==zeros(4,2)
    assert (rho*lifted).subs(s,0)==zeros(1,2)
    assert Matrix.hstack(lifted,c,d).det()==1
    J=G.subs(s,0).row_join(Q.subs(s,0))
    assert J.row_join(c).rank()==J.rank()+1
    return {"generic_gauge_rank":2,"null_gauge_rank":1,"gauge_square_and_relations":True,
            "visible_raw_coupling_coefficient_at_null":2,
            "unburied_torsion_line_has_charge_intertwining_retraction_over_normal_ring":True}


def seal(unburied, crossing, buried, graded):
    u,r,b,g=(json.loads(p.read_bytes()) for p in (unburied,crossing,buried,graded))
    assert g["source_sha256"]["unburied"]==sha(unburied)
    assert g["source_sha256"]["buried_torsion"]==sha(buried)
    assert b["source_sha256"]["crossing"]==sha(crossing)
    assert u["null_radical_dimension"]==16
    assert not u["unburied_physical_line_possible_on_locally_free_Q_quotient"]
    assert u["necessary_q_primary_torsion_exponent_for_unburied_physical_line"]==1
    assert u["necessary_generic_null_gauge_rank_drop_each_for_unburied_physical_line"]==128
    assert r["new_torsion_mode_crossing_rank"]==0
    assert r["square_free_old_physical_normal_factors_each"]==128
    return {
        "schema":"11d-unburied-ordinary-simple-splits-over-normal-Clifford-ring-v1",
        "source_sha256":{k:sha(p) for k,p in (("unburied_gate",unburied),("crossing",crossing),
                        ("buried_contrast",buried),("graded_replacement",graded))},
        "minimal_one_simple_central_torsion_exponent":1,
        "unburied_multiplicity_line_splits_over_normal_ring_not_just_at_null":True,
        "normal_propagating_wave_crossing_rank_each_parity":0,
        "normal_kinetic_has_no_mass_shell_pole_if_torsion_is_entire_kernel":True,
        "exact_raw_polynomial_mixing_control":control(),
        "scope":"finite strict actual polynomial gauge quotient near a generic smooth null divisor; unburied one-simple kernel with regular quadratic symbol; local normal-ring split, not a global trivialization"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("unburied","crossing","buried","graded","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.unburied,a.crossing,a.buried,a.graded)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
