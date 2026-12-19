#!/usr/bin/env python3
"""Literal metric-to-gravitino Jordan membership in the first r-degree test."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import p05_full32_cartan_offline_spin_overlap as O


def main():
    root = Path(__file__).resolve().parents[2]
    premise = root/'docs/11d-offshell-work/P05/p05_full32_nonminimal_null_rotation_raw_lift-20261203.json'
    digest = sha256(premise.read_bytes()).hexdigest()
    assert digest == 'c95b9fce97ffe16845043e7f5005f04dac099fd36e15f3c9e2f07f8c19940d85'
    gamma = O.table(1)
    K, L = gamma[(1,)], O.scale(gamma[(6,)], O.F(1,2))
    E = O.add((O.F(1,2),gamma[(2,)]),(O.F(1,2),gamma[(7,)]))
    M = O.scale(O.mul(E,K), O.F(1,2))
    assert not O.mul(M,M)
    assert O.mul(O.mul(M,L),M) == O.scale(K,O.F(1,2))
    nv = {'k':{}, 'ell':{'e':1}, 'e':{'k':-1}}

    # A section value after restriction to the component gravitino is a
    # map from the spectator spinor. N acts on target minus source.
    def step(t):
        out = defaultdict(lambda: defaultdict(O.F))
        for v, a in t.items():
            for v1,c in nv[v].items():
                for ij,u in a.items():
                    out[v1][ij] += c*u
            for ij,u in O.comm(M,a).items():
                out[v][ij] += u
        return {v:{ij:u for ij,u in a.items() if u} for v,a in out.items() if any(a.values())}

    def mod_gauge(t):
        return {v:a for v,a in t.items() if v != 'k'}

    x = {'ell':L}
    x3 = step(step(step(x)))
    assert mod_gauge(x3) == {'e':O.scale(K,-3)}
    assert not mod_gauge(step(x3))
    # N^3 on the metric input ell^2 is -3(k tensor e + e tensor k),
    # so the gamma contraction has exactly the same quotient output.
    minus_three_gamma_gauge = {'k':O.scale(E,-3), 'e':O.scale(K,-3)}
    assert mod_gauge(x3) == mod_gauge(minus_three_gamma_gauge)
    print(json.dumps({
        'schema':'p05-full32-nonminimal-bar-free-first-r-v1',
        'bound_raw_metric_receipt_sha256':digest,
        'metric_Jordan_order_on_actual_quotient':3,
        'metric_cube_gauge':'-3(k tensor e + e tensor k)',
        'gamma_identity':'N_spin Gamma_ell N_spin = Gamma_k/2',
        'ambient_component_column':'ell tensor Gamma_ell',
        'its_third_Hom_power_mod_actual_gravitino_gauge':'-3 e tensor Gamma_k',
        'gravitino_component_membership':True,
        'scope':'One projected metric Jordan condition. Not a common charge-linear lift on the full bar-free module.',
    },indent=2))


if __name__ == '__main__':
    main()
