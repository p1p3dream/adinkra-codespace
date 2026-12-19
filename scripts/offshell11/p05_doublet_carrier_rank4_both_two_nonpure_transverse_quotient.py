"""Eliminate both transverse freedoms via the two actual H translations."""
import json

import numpy as np

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat, Hn, MB
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import P, OUT, constants, rr
from p05_six_rank_four_tn_free_one_pure_curve import read


def quotient(c, normal, response, projective, gamma, m):
    """Closed-form probe test after fixing d_i k_i=0, with first-entry pivots."""
    p = int(projective[0]*projective[1]) % P
    assert p and p == int(projective[2]*projective[3]) % P
    sc = projective[::2]
    gm = [m, m @ c['mu'] % P]
    middle = np.zeros((2, 2), dtype=np.int64)
    for i in (0, 1):
        # k=e0 because the deviation direction was normalized in entry zero.
        middle[i, 1] = -int(gm[i] @ normal[i, :2])*pow(int(normal[i, 3]), -1, P) % P
        assert not ((gm[i] @ normal[i, :2]+middle[i] @ normal[i, 2:]) % P)
    u = np.r_[gm[0] @ gamma[0], gm[1] @ gamma[1]] @ c['join'] % P
    v = np.zeros(16, dtype=np.int64)
    v[OUT], v[4:6] = u, m
    assert all(np.array_equal(v @ c['middle'][i] % P, gm[i] @ gamma[i] % P) for i in (0, 1))

    profile, tables = [], []
    for i in (0, 1):
        one = []
        for j in (0, 1):
            g = v[12*j+2*i:12*j+2*i+2]
            a = v @ c['raw_middle'][i][j] % P
            profile.append(int(np.r_[g, a] @ normal[i]) % P)
            want = (g @ gamma[i]+sc[i]*a[0]*response[i])*pow(p, -1, P)
            one.append((want-v @ c['base'][i][j]-middle[i] @ c['corr'][i][j]) % P)
        tables.append(np.r_[one[1], one[0]] if i else np.r_[one[0], one[1]])
    pair = (tables[0]-tables[1]) % P
    tn = tables[0] @ c['right'] % P
    if not any(profile) and not np.any(pair) and not np.any(tn):
        lift = tables[0][c['cols']] @ c['tn_inv'] % P
        assert np.array_equal(lift @ c['tn'] % P, tables[0])
        eta = lift.tolist()
    else:
        eta = None
    return dict(outer=u.tolist(), middle_probes=middle.tolist(),
                profile_residual=profile, paired_residual=pair.tolist(),
                tn_residual=tn.tolist(), common_tn_shift=eta)


def main():
    old, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json',
                   'dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d')
    _, dh = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent-20261202.json',
                 '47461df916439fe76f34a2b78078310deff0fe616ce47235f183e66ce6defe79')
    assert all(m[4:12, :].is_zero_matrix for m in Bmat)
    assert all(m[4:12, :].is_zero_matrix for a in MB for m in a)
    assert all(m[OUT, :].is_zero_matrix for a in Hn for m in a)
    c = constants(P)
    assert not any(int(v) % P for v in (c['join'] @ np.column_stack(
        [m[OUT] for m in c['middle']]) - np.eye(8, dtype=np.int64)).flat)
    assert len(rr(c['tn'])[1][1]) == 6
    cases = []
    for w in old['witnesses']:
        a = w['scale_branches'][0]
        assert w['residue']['alpha'] == a['alpha']
        proj = np.array(w['projective_scales'])
        gram = np.array(a['gamma'])*pow(a['alpha'], -1, P) % P
        outs = [quotient(c, np.array(a['normal']), np.array(a['response']), proj, gram, m)
                for m in np.eye(2, dtype=np.int64)]
        assert all(any(k['profile_residual']) for k in outs)
        cases.append(dict(residue=w['residue']['param'], middle_generators=outs))
    print(json.dumps(dict(
        inputs=[ah, dh], prime=P, i_image=5, cases=cases,
        scope='Complete rational transverse quotient on the regular nonzero-scale chart; witness failures occur before the common TN equations.',
    ), indent=2))


if __name__ == '__main__':
    main()
