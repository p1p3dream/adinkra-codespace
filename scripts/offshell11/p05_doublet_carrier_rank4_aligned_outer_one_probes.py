"""Graph-only unequal-deviation exclusion and equal-nonzero probe reduction."""
from itertools import combinations
import json

import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read


def main():
    seed, sh = read(
        'six-rank-four-outer-two-mixed-probe-no-20261202.json',
        '157f455e3df1f401e3a046aada02063d49d2ccc383759f5487a33157daa567bb',
    )
    r, rh = read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json', seed['inputs'][3])
    atlas, gh = read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json', r['graph_atlas_sha256'])
    tn, th = read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json', seed['inputs'][1])
    raw, dh = read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json', seed['inputs'][2])
    _, ph = read(
        'six-rank-three-aligned-probe-sign-20261202.json',
        '4bd73d592b0d8b0e7a870f2d115717032af0fc4aeee235413f8c48aad775b7dd',
    )

    reduced = [[mf(6, 4, a).to_Matrix() for a in side['outer_maps']] for side in tn['cases']]
    assert reduced[0] == reduced[1][::-1]
    assert reduced[0][0].row_join(reduced[0][1]).rank() == 6
    corrections = []
    correction_dets = []
    for side in raw['sides']:
        c = [mf(3, 6, a).to_Matrix() for a in side['invisible_coefficients_before_metric_weights']]
        d = [s.Matrix.vstack(c[0][j, 2:], c[1][j, 2:])/4 for j in (0, 2)]
        amp = s.Matrix([[a[0, 0], a[0, 2]] for a in d])
        assert d == [s.Matrix.hstack(*(amp[j, k]*s.eye(2) for k in (0, 1))) for j in (0, 1)]
        assert amp.det() != 0
        correction_dets.append(str(amp.det()))
        corrections.append(d)
    assert corrections[0] == corrections[1][::-1]
    tn_outer = reduced[0][0].row_join(reduced[0][1]).col_join(
        corrections[0][0].row_join(corrections[0][1]))
    assert tn_outer.det() != 0

    gi = mf(16, 16, atlas['coframe_inverse'])
    probe = [(gi*mf(16, 4, side['middle_to_outer_probe_map'])).extract(
        [0, 1, 2, 3, 12, 13, 14, 15], range(4)) for side in r['mixed_mismatch_cases']]
    join_inverse = probe[0].hstack(probe[1]).inv().to_Matrix()
    prime, ii, u = (seed[k] for k in ('prime', 'i_mod_prime', 'quartic_root_mod_prime'))
    assert s.isprime(prime) and ii**2 % prime == prime-1

    def red(z):
        def rat(a):
            n, d = map(int, a.as_numer_denom())
            return n*pow(d, -1, prime) % prime
        a, b = s.sympify(z).as_real_imag()
        return (rat(a) + ii*rat(b)) % prime

    mu = mf(2, 2, atlas['right_middle_change']).to_Matrix()
    assert red(mu.det())
    x, y, t = s.symbols('x y t')
    graph_right = s.Matrix([[x, y]])*mu.applyfunc(red)
    wedges = [s.Matrix([-y, x]), s.Matrix([-graph_right[0, 1], graph_right[0, 0]])]
    cases = []
    assert seed['cases'][0]['quartic'] == seed['cases'][1]['quartic']
    for orient, case in enumerate(seed['cases']):
        quartic = s.Poly(s.sympify(case['quartic']), t, domain=s.QQ_I)
        assert quartic.degree() == 4 and quartic.is_irreducible and red(quartic.eval(u)) == 0
        leading, slope = case['annihilator']
        assert leading == 1
        d = s.diag(s.Matrix([[-u, 1]]), s.Matrix([[-u, 1]]))
        h = s.Matrix([[-slope, 1]])*d
        outer = s.diag(d, h) if orient else s.diag(h, d)
        w = (outer*join_inverse.applyfunc(red)).applyfunc(lambda a: a % prime)
        a = s.Matrix.hstack(*(w[:, 2*k:2*k+2]*wedges[k % 2] for k in range(4)))
        forms = [s.Poly(a[:, list(cols)].det(method='domain-ge'), x, y, modulus=prime)
                 for cols in combinations(range(4), 3)]
        table = s.Matrix([[int(f.coeff_monomial(x**(3-k)*y**k)) % prime
                           for k in range(4)] for f in forms])
        det = int(table.det()) % prime
        assert det != 0
        cases.append(dict(nonzero_deviation_side=case['side'], cubic_coefficients=[[int(v) for v in row] for row in table.tolist()],
                          cubic_coefficient_determinant=det))

    print(json.dumps(dict(
        input_sha256=[sh, rh, gh, th, dh, ph], prime=prime, i_mod_prime=ii,
        quartic_root_mod_prime=u, unequal_deviation_cases=cases,
        reduced_tn_join_rank=6, partner_reduced_and_correction_maps_reverse=True,
        correction_amplitude_determinants=correction_dets, tn_outer_det=str(tn_outer.det()),
    ), indent=2))


if __name__ == '__main__':
    main()
