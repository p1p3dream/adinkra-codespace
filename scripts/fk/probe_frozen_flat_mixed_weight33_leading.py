#!/usr/bin/env python3
"""Exact leading-power obstructions in the three weight-33 linear donors."""

import argparse
from pathlib import Path

from check_frozen_flat_a3_injectivity import PIN,axpy,exterior_gamma
from check_frozen_flat_a3_null_socle import scale,wedge
from count_frozen_Maxwell_top_packet import VECTOR,SPIN,exterior,tensor
from count_frozen_physical_anchor_packets import dimension,donor
from probe_frozen_flat_mixed_top_quadratic import FULL,PAIRS,P,mask,literal
from run_frozen_flat_top_leading import load,put,sh


def run(fixture,output):
    assert sh(fixture)==PIN
    g=[tuple(map(tuple,c)) for c in load(fixture)['gamma_columns']]
    def T(v):
        return exterior_gamma(g,v)
    def W(v):
        return exterior_gamma(g,v,wedge=True)
    decom=donor(tensor(exterior(VECTOR,2),exterior(SPIN,1)),0)
    assert {dimension(w):n for w,n in decom.items()}=={32:1,320:1,1408:1}
    for s in range(32):
        x={(0,s):1}
        assert T(W(x))==scale(x,11)
        for a in range(11):
            y={(1<<a,s):1}
            assert T(W(y))==axpy(scale(y,9),W(T(y)))

    source={
        32:(W(W({(0,s):1})) for s in range(32)),
        320:(W(axpy(scale({(1<<a,s):1},11),W(T({(1<<a,s):1})),-1))
             for a in range(11) for s in range(32)),
        1408:(axpy(scale({(mask(a),s):1},180),
                   W(axpy(scale(T({(mask(a),s):1}),20),W(T(T({(mask(a),s):1}))),-1)),-1)
              for a in PAIRS for s in range(32))
    }
    cases=[]
    for dim,u in source.items():
        tested=0; witness=None
        for j,B in enumerate(u):
            if not B:
                continue
            tested+=1
            if dim==320:
                assert not T(T(B))
            if dim==1408:
                assert not T(B)
            term=wedge(P,{(f,FULL^(1<<s)):(-1)**s*v for (f,s),v in B.items()})
            assert not wedge(P,term)
            Y=literal(term,g,(),False)
            if Y:
                row=min(Y)
                assert row[0]==FULL
                witness=dict(generator_ordinal=j,donor_terms=[[f,s,v] for (f,s),v in sorted(B.items())],
                             first_literal_row=row,nonzero_integer_value=Y[row],residual_rows=len(Y))
                break
        cases.append(dict(irrep_dimension=dim,multiplicity=1,projected_donors_tested=tested,
                          excluded_by_leading_power=witness is not None,witness=witness))
        print(dim,tested,witness is not None,flush=True)
    put(output,dict(schema='11d-flat-mixed-weight33-leading-power-v1',fixture_sha256=sh(fixture),
                    null_p=P,cases=cases,all_vector_spinor_trace_identities_checked=True,
                    failure_excludes_entire_irrep=True,unexcluded_is_not_a_global_witness=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('output',type=Path)
    run(**vars(p.parse_args()))
