"""Identify the pure-amplitude boundary by side-profile rank, not a scale replay."""
from collections import Counter
import hashlib
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import (
    P, constants, normal_points, projected_pairs, null, rr,
)
from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    old, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.json',
                   '242c5e6596a36df674ab19f33eb0229a5b6d2f6cbb6791b28900f01851ce465f')
    c = constants(P)
    normal = normal_points()
    cols, hits = projected_pairs(c, normal)
    counts = Counter()
    both_rank_three = common_h = 0
    dig = hashlib.sha256()
    for a, b in hits:
        h = [null(np.concatenate([cols[k][0, :, a, :], cols[k][1, :, b, :]]))
             for k in (0, 1)]
        if any(len(v) != 1 for v in h):
            continue
        h = [v[0] for v in h]
        e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ c['join'] % P
        tables = [np.concatenate([e[:, 4*j:4*j+4] @ c['profiles'][i][j]
                                  for j in ((1, 0) if i else (0, 1))]) % P
                  for i in (0, 1)]
        t = np.column_stack([v[:, :2] for v in tables])
        if len(rr(t)[1][1]) != 4:
            continue
        ranks = [len(rr(v)[1][1]) for v in tables]
        assert all(x in (2, 3) for x in ranks)
        shared = np.array_equal(h[0], h[1])  # both normalized by the same kernel rule
        if ranks == [3, 3]:
            both_rank_three += 1
            common_h += shared
        for i in (0, 1):
            if ranks[i] != 2:
                continue
            assert ranks[1-i] == 3 and not shared
            dig.update(f'{a},{b},{2*i}\n'.encode())
            counts[str(2*i)] += 1
    assert dict(counts) == old['boundary_scale_axes']
    assert dig.hexdigest() == old['boundary_index_digest']
    print(json.dumps(dict(
        input=sh, prime=P, i_image=5, axis_profile_rank=2, partner_profile_rank=3,
        axis_responses_independent=True, axes=dict(counts), axis_digest=dig.hexdigest(),
        both_profile_rank_three_pairs=both_rank_three,
        shared_response_among_both_profile_rank_three=common_h,
        scope='Rank characterization of the observed rational boundary, with exact regular-axis implication. Not a deformation exclusion.',
    ), indent=2))


if __name__ == '__main__':
    main()
