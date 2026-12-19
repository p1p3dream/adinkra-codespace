#!/usr/bin/env python3
"""Audit the final four inherited reads from the saved natural 100-row carry."""
from pathlib import Path
import argparse
import json
import numpy as np

from p05_full32_metric_d9_panel92_95_weyl_roster import A, P, Q, J, inputs, sha

CARRY_SHA = 'bf3123c7543c04d6e218e1fa0026d60fa87045e466c207f4c51854cc85790e8e'


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('carry', type=Path)
    cli.add_argument('bootstrap', type=Path)
    args = cli.parse_args()
    c, b = A.load(args.carry), A.load(args.bootstrap)
    assert sha(args.carry) == b['carry'] == CARRY_SHA
    assert b['all_100_old_crosses_verified'] and 'blocker' not in b
    assert b['rows'] == list(range(100, 104))
    _, y = inputs()
    q = c['literal_natural100_carry']
    tops, piv = (list(map(tuple, q[k])) for k in ('top_ids', 'kernel_ids'))
    assert len(tops) == 42 and len(piv) == 58
    ids = tops + piv
    prior = {tuple(k): v for k, v in q['raw_cache']}
    new = {tuple(k): v for k, v in b['new_cache']}
    assert set(new) == set(ids) and len(b['new_cache']) == 100
    assert all(len(new[k]) == 4 and all(isinstance(v, int) for v in new[k]) for k in ids)
    U, T = (np.array(q[k], dtype=np.int64) for k in ('top_matrix', 'tau'))
    X = np.array([prior[k] for k in ids], dtype=np.int64).T
    X1 = np.array([new[k] for k in ids], dtype=np.int64).T
    G = np.vstack((np.hstack((U, U @ T % P)), X))
    assert G.shape == (100, 100)
    assert J.determinant(G, P) == q['unit'] == b['old_unit'] == 5055
    correction = np.array(q['kernel_coefficients'], dtype=np.int64)
    # btop is stored in the raw-column basis, not the Schur basis.
    witness = np.r_[np.asarray(q['btop']), correction] % P
    assert (G @ witness % P).tolist() == q['verified_product'] == y[:100].tolist()
    inherited = (X1 @ witness) % P
    residual = (y[100:104] - inherited) % P
    assert inherited.tolist() == b['old_witness']
    assert y[100:104].tolist() == b['target']
    assert residual.tolist() == b['projected_residual']
    K = (X[:, 42:] - X[:, :42] @ T) % P
    E = (X1[:, 42:] - X1[:, :42] @ T) % P
    L = E @ Q.T.inverse(K) % P
    assert E.tolist() == b['old_cross']
    assert L.tolist() == b['prefix_eliminator']
    assert np.array_equal(L @ K % P, E)
    print(json.dumps(dict(schema='p05-d9-final-selected-cross-audit-v1',
                          carry=sha(args.carry), bootstrap=sha(args.bootstrap),
                          prime=P, natural100_unit=5055,
                          old_common_substitution_verified=True,
                          complete_selected_cells=400, rows=b['rows'],
                          target=b['target'], inherited=b['old_witness'],
                          residual=b['projected_residual'],
                          checked_prefix_eliminator=True),
                     sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
