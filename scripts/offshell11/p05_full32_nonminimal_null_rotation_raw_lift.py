#!/usr/bin/env python3
"""Exact fourth null-rotation witness for the minimal raw-gauge lift sector."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import p05_full32_cartan_offline_spin_overlap as O


def main():
    root = Path(__file__).resolve().parents[2]
    paths = ['adynkra-11d-finite-koszul-comparison-20260913.md',
             'adynkra-11d-source-pairing-degree-gate-20260913.md',
             'adynkra-11d-complete-curved-resolution-proof-20260912.md']
    hashes = ['09d044edb61114e55e4ceaaced6f6f38f70a8d78a666c3523026b8e0b691e75b',
              'a1c9f8f5499761af0e909602b4fe4c2b964ebe11bf62d4ce626e3cfa4c7689d6',
              '9fc2ee55335c948bb379775a850595263fcad313729dd711810481c65535c0a3']
    assert [sha256((root/'docs'/p).read_bytes()).hexdigest() for p in paths] == hashes
    gamma = O.table(1)
    K = gamma[(1,)]
    L = O.scale(gamma[(6,)], O.F(1,2))
    E = O.add((O.F(1,2),gamma[(2,)]),(O.F(1,2),gamma[(7,)]))
    N = O.scale(O.mul(E,K), O.F(1,2))
    assert O.mul(E,E) == O.I and not O.mul(N,N)
    assert not O.comm(N,K) and O.comm(N,L) == E and O.comm(N,E) == O.scale(K,-1)

    M = {'k':{}, 'ell':{'e':1}, 'e':{'k':-1}}

    def step(x):
        y = defaultdict(int)
        for (a,b),c in x.items():
            for t,v in M[a].items():
                y[t,b] += c*v
            for t,v in M[b].items():
                y[a,t] += c*v
        return {k:c for k,c in y.items() if c}

    panels = []
    cur = {('ell','ell'):1}
    for _ in range(6):
        panels.append(cur)
        cur = step(cur)
    assert panels[4] == {('k','k'):6} and not panels[5]
    for a in M:
        gauge = {(a,'k'):1, ('k',a):1}
        if a == 'k':
            gauge = {('k','k'):2}
        for _ in range(3):
            gauge = step(gauge)
        assert not gauge
    print(json.dumps({
        'schema':'p05-full32-nonminimal-null-rotation-raw-lift-v1',
        'bound_comparisons_sha256':dict(zip(paths,hashes)),
        'literal_spin_rotation':'(Gamma_(2)+Gamma_(7)) Gamma_k / 4',
        'literal_vector_action':M,
        'metric_powers_from_ell_tensor_ell':[
            [[a,b,c] for (a,b),c in sorted(x.items())] for x in panels],
        'fourth_witness_coefficient':6,
        'third_power_kills_actual_metric_gauge':True,
        'scope':'All U-of-raw-minimal-representative sections fail; no full-polynomial exclusion.',
    },indent=2))


if __name__ == '__main__':
    main()
