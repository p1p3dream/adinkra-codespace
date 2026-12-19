#!/usr/bin/env python3
"""Test multivariate mass-shell row identities after substituting literal curls."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_global_origin import Global, reduce_row, sha
from solve_descendant_prolongations import Q, add, echelon


def momenta(d):
    return tuple(combinations_with_replacement(range(11), d))


def curl_terms(mask):
    return [(axis, mask ^ (1 << axis), (-1) ** ((mask & ((1 << axis)-1)).bit_count()))
            for axis in range(11) if mask & (1 << axis)]


def spinor_curl(g, row, tau, prefix=()):
    result = {}
    for k, c in row.items():
        v, j = divmod(k, 55)
        spin = g.r_spin(tau, v, j)
        for a, mask, z in curl_terms(g.rr[j]):
            out = mask.bit_length()-1
            add(result, (tuple(sorted((*prefix, v, a))), out, spin), c*z)
    return result


def shift(g, indices):
    result = 0
    for a in indices:
        result ^= g.bs[a]
    return result


def q_r_target(g, prefix, tau, j):
    result = {}
    t = tau ^ shift(g, prefix) ^ g.flips[g.rr[j]]
    for i in range(11):
        for a, mask, z in curl_terms(g.rr[j]):
            out = mask.bit_length()-1
            coeff = z * (-1 if i==0 else 1)
            add(result,(tuple(sorted((*prefix, i,i,a))),out,t),coeff)
    return result


def indexed(rows, tests):
    keyset = sorted(set().union(*(r.keys() for r in (*rows,*tests))))
    ids = {k:i for i,k in enumerate(keyset)}
    return [[{ids[k]:v for k,v in row.items()} for row in xs] for xs in (rows,tests)]


def exact_replay(g, spaces, offset):
    tau = 0
    rows=[]
    generators = momenta(1+offset)
    for prefix in generators:
        sector = tau ^ shift(g,prefix)
        for rel in spaces[sector]:
            r=spinor_curl(g,rel,sector,prefix)
            if r:
                rows.append(r)
    tests=[q_r_target(g,prefix,tau,j) for prefix in momenta(offset) for j in range(55)]
    # The grading assigns exactly one spin to a given coefficient and vector slot.
    weights={}
    for (monomial,j,s) in set().union(*(r.keys() for r in (*rows,*tests))):
        k=monomial,j
        assert k not in weights or weights[k]==s
        weights[k]=s
    r,t=indexed(rows, tests)
    basis=echelon(r)
    left=[reduce_row(row,basis) for row in t]
    no=[i for i,row in enumerate(left) if row]
    residual=echelon(left)
    return dict(monomial_multiplier_degree=offset,nonzero_relations=len(rows),
                available_columns=len(weights),exact_rank=len(basis),tested=len(t),
                unproved_rows=no,independent_unproved_combinations=len(residual),
                independent_unproved_combinations_all_32_sectors=32*len(residual))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('linear_basis',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--offset',type=int,choices=(0,1),default=0)
    a=p.parse_args()
    fixture=json.loads(a.fixture.read_text())
    g=Global(fixture)
    data=json.loads(a.linear_basis.read_text())
    assert data['fixture_sha256']==sha(a.fixture) and data['tau']==0
    basis={i:{n:Q(x,y) for n,x,y in row} for i,row in enumerate(data['rows'])}
    assert len(basis)==220
    spaces=g.transport_pR(basis,0)
    assert all(len(z)==220 for z in spaces.values())
    exact=exact_replay(g,spaces,a.offset)
    out=dict(schema='11d-global-descendant-literal-curl-mass-shell-row-test-v1',
             fixture_sha256=sha(a.fixture),linear_basis_sha256=sha(a.linear_basis),
             proof=exact, scope='Exact polynomial row membership after literal spinor curl substitution in the established second-prolongation rows. Nonmembership is not a counterexample to the full descendant.')
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print({k:len(v) if isinstance(v,list) else v for k,v in exact.items()},flush=True)


if __name__=='__main__':
    main()
