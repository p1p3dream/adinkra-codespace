#!/usr/bin/env python3
"""Check the completed final-panel vectors, native witnesses, and separator."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel92_95_weyl_roster import (
    A, DOC, J, P, Q, CARRY100, CROSS100, context, d9, sha,
)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('receipt', type=Path)
    x = ap.parse_args().receipt
    q = A.load(x)
    carry = DOC / 'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _, _, rows, _, tops, piv, raw, _, _, U, T, _, W, C, r = context(carry, 100)
    assert q['carry'] == CARRY100 and q['cross'] == CROSS100
    assert q['rows'] == rows and q['target'] == r.tolist()
    assert q['unchanged_selected_cells'] == 400
    assert q['parked']['42111']['stage'] == ['normalized shared adjoint', '42111', 96]
    assert not q.get('blocker')
    known = {k: U @ T[:, i] % P for i, k in enumerate(piv)}
    read, bind = [], []
    peak = 0
    for g in q['groups']:
        lab = g['highest']
        ids = list(map(tuple, g['ids']))
        ctl = list(map(tuple, g.get('controls', [])))
        if not g['axes']:
            assert lab in {s['stage'][1] for s in q['new_cap_blockers']}
            continue
        assert [a['row'] for a in g['axes']] == rows
        assert all(k in piv for k in ctl)
        new = ids[:len(ids)-len(ctl)]
        assert set(new).isdisjoint(tops+piv) and ids[len(new):] == ctl
        origin = x.with_name(q['binding_origins'][lab])
        assert sha(origin) == q['native_frames'][lab]['sha256']
        b0 = next(b for b in A.load(origin)['new_bindings'] if b['highest'] == lab)
        bundle = origin.with_name(origin.stem+f'-{lab}-binding.tgz')
        assert sha(bundle) == b0['binding_sha256']
        h = b0['right_highest']
        norms = b0['normalization']['unit_pivots']
        assert h['minor'] and h['rank'] + h['highest_multiplicity'] == h['weight_size']
        assert [norms[k[3]] for k in ids] == g['native_norms'] and all(norms)
        # Both components of each control individually have cached literal values.
        S = np.array([raw[k] for k in ctl], dtype=np.int64).T
        B = np.array([known[k] for k in ctl], dtype=np.int64).T
        assert (W @ S % P).tolist() == g['nonzero_cached_control_parts']
        assert np.array_equal(W @ S % P, C @ B % P)
        for a in g['axes']:
            dot = x.with_name(x.stem+f'-{lab}-row{a["row"]}-dots.json')
            assert a['literal_branch']['compared_nonzero'] and sha(dot) == a['literal_dot_table']
            assert a['values'][len(new):] == [0]*len(ctl)
            peak = max(peak, a['charged'])
        values = np.array([a['values'] for a in g['axes']]).T
        read += [dict(id=list(k), vector=v.tolist()) for k, v in zip(new, values[:len(new)], strict=True)]
        bind.append(dict(highest=lab, bundle=sha(bundle), rank=h['rank'], right_slice=h['weight_size'],
                         right_highest_minor=h['minor'], copy_norms=g['native_norms'],
                         accepted_controls=[list(k) for k in ctl]))
    assert peak <= Q.CAP and read == q['tested']
    M = np.array([a['vector'] for a in read], dtype=np.int64).T
    G = np.array(q['projected_matrix'], dtype=np.int64)
    assert G.shape == (4, 2)
    rk = Q.B.minor(M)['rank']; ak = Q.B.minor(np.column_stack((M, r)))['rank']
    assert rk == q['projected_rank'] == Q.B.minor(G)['rank'] == 2
    assert ak == q['augmented_rank'] == 3
    ell = np.array(q['separator']['weights'], dtype=np.int64)
    assert not (ell @ M % P).any()
    assert ell @ r % P == q['separator']['target'] == 51509
    # Rows 100, 101, 102 in natural order, with columns gain 1, gain 2, target.
    minor = J.determinant(np.column_stack((G, r))[:3], P)
    assert minor
    print(json.dumps(dict(schema='p05-d9-final-projected-weyl-test-audit-v1', receipt=sha(x),
                          cross=CROSS100, carry=CARRY100, prime=P, rows=rows, target=r.tolist(),
                          tested=read, pivot_ids=q['pivot_ids'], new_image_rank=rk,
                          new_augmented_rank=ak, augmented_natural_first3_minor=minor,
                          separator=q['separator'], preserved_selected_cells=400,
                          native_provenance=bind, capped_unread=q['new_cap_blockers'],
                          parked_unread=q['parked'], largest_complete_charge=peak),
                     sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
