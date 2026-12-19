#!/usr/bin/env python3
"""Factorized support and actual t-gauge control for a partial W65 height shift."""
from argparse import ArgumentParser
import json
from math import comb
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, zeros

from seal_component_euler_action_signature import sha


def control():
    t=Symbol("t")
    ev=[m for m in range(16) if m.bit_count()%2==0]
    od=[m for m in range(16) if m.bit_count()%2==1]
    n=len(ev)
    make=lambda out,inp,j:Matrix([
        [(-1)**((a&((1<<j)-1)).bit_count()) if b==a^(1<<j) else 0 for a in inp]
        for b in out])
    B=[make(ev,od,j) for j in range(4)]
    F=[make(od,ev,j) for j in range(4)]
    CB=Matrix([[int(m.bit_count()==1) for m in od]])
    CF=Matrix([[int(m==0) for m in ev]])
    for selected in (4,2):
        P=diag(*(int(m.bit_count()==selected) for m in ev))
        U=eye(n)-P
        rawB=[(U+t*P).multiply(b).row_join(zeros(n,1)).col_join(CB.row_join(Matrix([[3]]))) for b in B]
        rawF=[(f*(t*U+P)).row_join(zeros(n,1)).col_join((t*CF).row_join(Matrix([[5*t]]))) for f in F]
        fail=0
        for a in range(4):
            for b in range(a,4):
                for x,y in ((rawB,rawF),(rawF,rawB)):
                    resid=(x[a]*y[b]+x[b]*y[a]-2*t*int(a==b)*eye(n+1)).applyfunc(lambda e:e.expand())
                    assert resid[:n,:]==zeros(n,n+1)
                    fail+=sum(e.subs(t,0)!=0 for e in resid[n,:])
            KB=t*t*U-P
            KF=t*eye(n)
            assert (KB*rawB[a][:n,:n]+rawF[a][:n,:n].subs(t,-t).T*KF).applyfunc(lambda e:e.expand())==zeros(n)
        if selected==4:
            assert fail==0
        else:
            assert fail>0
            mutation=fail
    return {"colors":4,"raw_polynomial_closure_checks":20,"actual_t_gauge":True,
            "unsafe_degree2_mutation_constant_residual_cells":mutation}


def seal(line, odd_gate):
    w, r=(json.loads(p.read_bytes()) for p in (line,odd_gate))
    n,m=w["generic_line_even_odd"]
    assert n==m==2129920 and r["odd_timelike_quotient_rank"]==n
    assert w["Fock_real_structure"]=="antilinear occupation complement, sign (-1)^sum(zero-based occupied modes)"
    # The original representative's explicit embeddings, not every
    # degree mixture allowed by the character table.
    old_positive_even={0,2,14,16}
    old_positive_odd={1,15}
    old_odd_neighbors={d+j for d in old_positive_odd for j in (-1,1)}
    degree=8
    assert old_positive_even==old_odd_neighbors and degree not in old_positive_even
    assert {7,9}.isdisjoint(old_positive_odd)
    occ=[m for m in range(1<<16) if m.bit_count()==degree]
    for state in occ:
        assert (state^65535).bit_count()==degree
        assert all((state^(1<<j)).bit_count() in (7,9) for j in range(16))
    k=54*len(occ)
    assert k==54*comb(16,8)==694980
    nf_pos=n-k-r["positive_degree_F_support_dimension"]
    assert nf_pos==1434765
    return {
        "schema":"11d-W65-partial-even-height-actual-line-gauge-v1",
        "source_sha256":{"uniform_W65":sha(line),"full_raise_odd_gate":sha(odd_gate)},
        "raised_positive_Fock_degree":degree,"raised_even_dimension":k,
        "raised_subspace_odd_neighbor_degrees":[7,9],
        "Fock_neighbor_edges_checked":16*len(occ),
        "timelike_free_dimensions":[n,m],"actual_old_t_gauge_ranks":[56,32],
        "each_charge_auxiliary_input_degree_one_ranks_B_F":[k,nf_pos],
        "even_kinetic_origin_rank":k,"odd_kinetic_origin_rank":0,
        "compact_exact_raw_tail_control":control(),
        "scope":"exact changed W65 polynomial timelike line with actual old gauge and unchanged old raw arrows; no boost, null spectrum, or eleven-variable lift"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("line","odd_gate","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.line,a.odd_gate)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
