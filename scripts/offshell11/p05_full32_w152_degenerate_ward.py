#!/usr/bin/env python3
"""Generic real opposite-Ward ranks of the selected W152 scalar carrier."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, simplify

from p05_full32_rest_forward import sha


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    sources={k:p05/v for k,v in {
        "character":"p05_full32_rest_character-20261202.json",
        "selector":"p05_full32_scalar_one120_selector-20261203.json",
        "metric_gate":"p05_full32_w152_metric_gate-20261203.json",
        "ordinary_reverse":"p05_full32_rest_reverse-20261202.json",
        "single_120_stationary":"p05_full32_scalar_rank_one_gauge-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in sources.items()}
    char,sel,metric,old,one=[json.loads(p.read_text()) for p in sources.values()]
    assert sel["input_sha256"]["character"]==hashes["character"]
    assert metric["input_sha256"]["selector"]==hashes["selector"]
    assert one["input_sha256"]["ordinary_reverse"]==hashes["ordinary_reverse"]
    assert not one["rank_one_can_retain_old_stationary_kinetic"]
    assert sel["right_120_selector_rank"]==120 and sel["negative_conjugate_pair_rank"]==32
    support=[sum(x) for x in zip(*(char["twisted_multiplicities"][c] for c in ("16+","16-")))]
    assert support==[2,0,4,4,3,4,3]
    assert metric["positive_and_negative_multiplicities"][1]==support
    assert Q(old["ordinary_rest_pairing_weights"]["metric_traceless"])==Q(1,4)
    assert one["old_inertia_even_odd"]==[[174,1,0],[288,32,0]]

    J=Matrix([[0,-1],[1,0]])
    Z=Matrix([[1,0],[0,-1]])
    b,c,t=Symbol("b",real=True),Symbol("c",real=True),Symbol("t",real=True)
    C=b*eye(2)+c*J
    assert J**2==-eye(2) and J.T==-J and Z@J@Z==-J
    assert simplify(C.det()-b*b-c*c)==0
    assert Z*C.T*Z==C
    C_t=(1+t*t)*eye(2)+(t/(1+t*t))*J
    assert C_t.subs(t,-t).T==C_t
    # Nonzero skew coefficient need not lead to a definite stationary pullback.
    # Compact representation types, rather than a false symmetric-Schur
    # inference, rule out the spinor-only sector.
    L=Matrix([[1,0],[t,0],[0,1],[0,-t]])
    H=L.subs(t,-t).T*(t*diag(J,J))*L
    assert H.applyfunc(simplify)==diag(-2*t*t,2*t*t)

    sizes={"120":120,"real_spinor_pair":32}
    table=[]
    for rank,names,radical,outcome in [
        (0,[],list(sizes),"zero action"),
        (32,["real_spinor_pair"],["120"],"no compact-equivariant traceless metric 54; old positive stationary block cannot be recovered"),
        (120,["120"],["real_spinor_pair"],"single real 120 stationary action has semidefinite leading coefficient"),
        (152,list(sizes),[],"no generic radical; the separate fixed W152 null-trait veto applies"),
    ]:
        assert sum(sizes[x] for x in names)==rank
        r=sum(sizes[x] for x in radical)
        table.append({
            "generic_kinetic_multiplicity_rank":rank,
            "kinetic_support":names,
            "generic_radical_types":radical,
            "radical_rank_per_parity":r*32768,
            "quotient_dimensions_per_parity_if_whole_radical_is_actual_gauge":rank*32768,
            "stationary_or_trait_disposition":outcome,
        })
    return {
        "schema":"p05-full32-w152-degenerate-ward-v1",
        "scope":"Selected real rational W152 time line, compact-equivariant stationary old action. No special-point gauge rank asserted.",
        "input_sha256":hashes,
        "real_opposite_ward_spinor_pair":"b(t) I+c(t) J, J^2=-1, b even, c odd in rational valise",
        "spinor_pair_rank_one_possible_over_R_t":False,
        "spinor_pair_old_traceless_metric_multiplicity":support[1],
        "rank_cases":table,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
