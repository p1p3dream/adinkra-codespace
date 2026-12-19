"""A unit outer-normal obstruction to t on the exactly reversible boundary."""
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import P, constants
from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    r, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_reversal-20261202.json',
                 'afd22748a2740ede1a91e86c6d7bc52abe4ec5425956051509608f9cb5fe3191')
    c = constants(P)
    cases = []
    for w in r['cases']:
        n = np.array(w['normals'])
        h = np.array(w['common_response'])
        eps = w['reversal_sign']
        z = np.array([-n[0, 3], n[0, 2]]) % P
        j = next(j for j in (0, 1) if z[j])
        v = int(z[j])
        z = z*pow(v, -1, P) % P

        def residual(a):
            u = np.r_[a, eps*a] @ c['join'] % P
            return [int(u[4*k:4*k+4] @ c['profiles'][i][k] @ n[i]) % P
                    for i in (0, 1) for k in (0, 1)]

        assert not any(residual(h))
        rows = [z @ t % P for t in c['corr'][0]]
        res = [residual(a) for a in rows]
        units = [[i, j, v] for i, row in enumerate(res) for j, v in enumerate(row) if v]
        assert units and all(any(row) for row in res)
        cases.append(dict(normals=w['normals'], kind=w['kind'], sign=eps,
                          middle_pivot=[j, v], deviation=z.tolist(),
                          correction_rows=[a.tolist() for a in rows],
                          normal_residuals=res, chosen_unit=units[0]))
    assert len(cases) == 8
    print(json.dumps(dict(
        input=sh, prime=P, i_image=5, cases=cases,
        scope='t vanishes exactly at every reversible lift specializing to these eight rational boundary residues.',
    ), indent=2))


if __name__ == '__main__':
    main()
