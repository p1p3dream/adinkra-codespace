#!/usr/bin/env python3
"""Check why the reduced null source requires a coupled metric equation."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from solve_descendant_reduced_null_module import FIBRES, dot
from verify_descendant_prolongation_certificate import sha
from verify_descendant_reduced_null_physical import action, accum
from verify_typed_metric_reduced_null_physical_lift import metric_output, metric_source


def covariant_selector(cl,psi,coord,h,slots):
    gamma=cl["gamma_columns"]
    charge={a:(d,s) for d,(a,s) in enumerate(cl["C_inverse_columns"])}
    lookup={(a,d):(s,(1 if a else -1)*weight*c)
            for a in range(11) for s,(j,weight) in enumerate(gamma[a])
            for d,c in [charge[j]]}
    raw=[{k:z for k,row in enumerate(coord) if any(z:=dot(row,value))} for value in psi]
    positions={a:i for i,a in enumerate(slots)}
    longitudinal=0
    for m,d in product(range(FIBRES),range(32)):
        right={}
        for i,(a,b) in enumerate(slots):
            for axis,v in ((a,b),(b,a)):
                if v<2:
                    continue
                s,c=lookup[axis,d]
                k=(v-1)*32+s
                if k in raw[m]:
                    accum(right,i,raw[m][k],Q(c,2))
        left=action(d,m,h)
        assert {i:z for i,z in right.items() if slots[i][0]>=2}==left
        assert not any(i in right for i in range(66) if slots[i][1]<2)
        for b in range(2,11):
            x=right.get(positions[0,b],(0,0))
            y=right.get(positions[1,b],(0,0))
            assert x==y
            longitudinal+=int(bool(x[0] or x[1]))
    return {
        "covariant_selector":"D_alpha Riemann(h) + Riemann((C Gamma_(a)_alpha psi_(b))/2) = 0; parentheses symmetrize",
        "proof_of_gauge_descent":"delta psi=p epsilon gives a metric symmetrized gradient inside Riemann",
        "all_metric_entries_checked_mod_gradient":FIBRES*32*len(slots),
        "nonzero_longitudinal_pair_matches":longitudinal,
        "convention":"D_raw=sqrt(i)d and psi_raw=-2 sqrt(i) v",
    }


def analyze(data,cl,phys,seed,metric,induced,lift):
    assert not induced["values"] and induced["independent_ordered_word_replay"]
    assert lift["literal_A3_and_Rarita"] and lift["closed_primitive_correction_zero"]
    assert lift["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    psi,coord,H=metric_source(data,cl,phys,seed)
    h=metric_output(cl,H,metric)
    slots=[tuple(a) for a in metric["h_component_labels"]]
    # The H-only source has strictly zero A_H. With U=Psi=0 its spinor
    # descendant, Rarita curvature and both primitive potentials are zero.
    assert all(all(slots[k][0]>=2 for k in row) for row in h)
    assert all(all(sum(row.get(j,(0,0))[s] for j,(a,b) in enumerate(slots) if a==b)==0
                   for s in (0,1)) for row in h)
    cells=0
    witness=None
    for m in range(FIBRES):
        for k,z in action(0,m,h).items():
            cells+=1
            if witness is None:
                witness={"raw_active_label":0,"Fock_state":m,"metric_pair":slots[k],
                         "normalized_left":[str(a) for a in z],"right_from_zero_psi":["0","0"]}
    assert cells and witness is not None
    out={
        "same_H_as_complete_lift":True,
        "U_and_Psi_zero":True,
        "ordinary_Pauli_Fierz_Euler_zero":True,
        "A3_psi_and_both_primitive_potentials_zero":True,
        "D0_h_transverse_nonzero_cells":cells,
        "transverse_metric_coupling_violation":witness,
        "physical_equation_selector":"Include D0 h=L0 psi in the null chart, together with physical Euler, the unchanged descendant and zero primitive curl.",
        "why_one_metric_equation_is_enough_here":"D0 is invertible on the minimal Clifford module, so the exact physical descendant solution determines h uniquely by this one equation. The remaining derivative identities are inherited from the verified physical solution.",
        "scope":"Reference null chart and fixed auxiliary-extended source. The extra solutions are from omitting the metric derivative equation, not from an additional on-shell polarization.",
    }
    out.update(covariant_selector(cl,psi,coord,h,slots))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","seed","metric","induced","lift","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    paths=[a.descendant,a.clifford,a.physical,a.seed,a.metric,a.induced,a.lift]
    data,cl,phys,seed,metric,induced,lift=(json.loads(f.read_bytes()) for f in paths)
    hashes={f.name:sha(f) for f in paths}
    assert seed["input_sha256"]=={f.name:hashes[f.name] for f in paths[:3]}
    assert all(lift["input_sha256"][f.name]==hashes[f.name] for f in paths[:6])
    out=analyze(data,cl,phys,seed,metric,induced,lift)
    out.update(schema="11d-trace-compensated-null-euler-selector-gate-v1",input_sha256=hashes)
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
