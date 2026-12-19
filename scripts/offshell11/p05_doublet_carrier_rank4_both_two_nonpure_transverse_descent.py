"""Sign-free transverse system over the unnormalized H scale line."""
import json

import numpy as np

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat, Hn, MB
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import P, OUT, constants, rr
from p05_six_rank_four_tn_free_one_pure_curve import read


def matrices(c, normal, response, projective, gamma):
    """Use v_outer=alpha*u, leave common shifts and literal deviations alone."""
    sc = projective[::2]
    p = int(projective[0]*projective[1]) % P
    assert p and p == int(projective[2]*projective[3]) % P

    def equations(m, x):
        v = np.zeros(16, dtype=np.int64)
        v[OUT], v[4:6], v[6:12] = x[:8], m, x[8:14]
        d = x[14:].reshape(2, 2)
        out = []
        for i in (0, 1):
            for j in (0, 1):
                g = v[12*j+2*i:12*j+2*i+2]
                middle = v @ c['raw_middle'][i][j]
                outer = v @ c['base'][i][j]+d[i] @ c['corr'][i][j]
                out.append(np.r_[g, middle] @ normal[i])
                out.extend(p*outer-g @ gamma[i]-sc[i]*middle[0]*response[i])
            g = m if i == 0 else m @ c['mu']
            out.append(np.r_[g, d[i]] @ normal[i])
            out.extend(v @ c['middle'][i]-g @ gamma[i]-sc[i]*d[i, 0]*response[i])
        return np.array(out) % P

    m0, x0 = np.zeros(2, dtype=np.int64), np.zeros(18, dtype=np.int64)
    a = np.column_stack([equations(m0, x) for x in np.eye(18, dtype=np.int64)])
    b = np.column_stack([-equations(m, x0) for m in np.eye(2, dtype=np.int64)])
    return a, b, p


def main():
    r, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json',
                 'dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d')
    assert all(m[4:12, :].is_zero_matrix for m in Bmat)
    assert all(m[4:12, :].is_zero_matrix for a in MB for m in a)
    assert all(m[OUT, :].is_zero_matrix for a in Hn for m in a)
    c = constants(P)
    cases = []
    for w in r['witnesses']:
        a = w['scale_branches'][0]
        proj = np.array(w['projective_scales'])
        gamma = np.array(a['gamma'])*pow(a['alpha'], -1, P) % P
        normal, h = np.array(a['normal']), np.array(a['response'])
        m, rhs, p = matrices(c, normal, h, proj, gamma)
        coeff = rr(m)[1]
        aug = [rr(np.column_stack([m, rhs[:, i]]))[1] for i in (0, 1)]
        assert len(coeff[1]) == 16 and all(len(k[1]) == 17 for k in aug)
        cases.append(dict(residue=w['residue']['param'], scale_product=p,
                          coefficient_minor=coeff, augmented_minors=aug))
    print(json.dumps(dict(
        input=sh, prime=P, i_image=5, cases=cases,
        exact_vanishing=dict(outer_baseline_on_outer=True,
                             middle_read_on_middle_and_tn=True,
                             outer_channel_middle_read_on_middle_and_tn=True),
        scope='Rational descent of the transverse consistency test; open component-local obstruction.',
    ), indent=2))


if __name__ == '__main__':
    main()
