"""Projective normal atlas and exact dimension bounds for the neither-pure profile."""
import hashlib
from itertools import combinations
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_six_rank_four_tn_free_one_pure_curve import J, frames, read

P, II = 1009, 469
X, Y = s.symbols('x0:4'), s.symbols('y0:4')
V = X + Y
N = [s.Matrix(X), s.Matrix(Y)]
R = s.GF(P).poly_ring(*V)


def reduce(a):
    def rat(t):
        n, d = map(int, t.as_numer_denom())
        return n * pow(d, -1, P) % P

    ar, ai = a.as_real_imag()
    return (rat(ar) + II * rat(ai)) % P


def dm(x):
    return DomainMatrix.from_Matrix(x).convert_to(R).to_dense()


def emit(p):
    return str(R.to_sympy(p)).replace('**', '^').replace(' ', '')


def minors(matrix, size):
    return (
        matrix.extract(rows, cols).det()
        for rows in combinations(range(matrix.shape[0]), size)
        for cols in combinations(range(matrix.shape[1]), size)
    )


def main():
    _, sh = read('p05_doublet_carrier_rank4_both_two_slice_join-20261202.json',
                 '8a23fcfc5f39983448cf701c151647fc642d36907ea75dbd3ebbe257579a20f1')
    assert s.isprime(P) and II**2 % P == P - 1
    f = [[frames[i][j].applyfunc(reduce) for j in (0, 1)] for i in (0, 1)]
    join = J.applyfunc(reduce)
    mats = [dm(s.Matrix.hstack(*[
        join[4*k:4*k+4, 4*j:4*j+4]*f[i][j]*N[i]
        for i in (0, 1) for j in (0, 1)
    ])) for k in (0, 1)]
    dets = [m.det() for m in mats]
    for p in dets:
        assert p and {(sum(m[:4]), sum(m[4:])) for m in p.to_dict()} == {(2, 2)}

    code = f'ring r={P},({",".join(map(str,V))}),dp; option(redSB);\n'
    code += '\n'.join(f'poly f{i}={emit(d)};' for i, d in enumerate(dets))
    code += '\nprint(deg(gcd(f0,f1))); print(dim(std(ideal(f0,f1))));\n'
    tests = {}
    for i in (0, 1):
        tests[f'response_{i}_rank_at_most_two'] = [f'f{1-i}', *map(emit, minors(mats[i], 3))]
    tests['left_middle_normal_zero'] = ['f0', 'f1', 'x2', 'x3']
    tests['right_middle_normal_zero'] = ['f0', 'f1', 'y2', 'y3']
    for j in (0, 1):
        slot = dm(s.Matrix.hstack(*[f[i][j]*N[i] for i in (0, 1)]))
        tests[f'physical_slot_{j}_constraint_rank_at_most_one'] = ['f0', 'f1', *map(emit, minors(slot, 2))]
    for k, gens in enumerate(tests.values()):
        code += f'ideal a{k}={",".join(gens)}; print(dim(std(a{k})));\n'
    result = subprocess.run(['Singular', '-q'], input=code+'quit;\n',
                            text=True, capture_output=True, check=True)
    assert not result.stderr.strip(), result.stderr
    gcd_degree, affine_dim, *bounds = map(int, result.stdout.split())
    assert gcd_degree == 0 and affine_dim == 6
    assert bounds == [4, 4, 4, 4, 5, 5]
    data = dict(
        input=sh, prime=P, i_image=II,
        reduced_quartic_monomial_counts=[len(p.to_dict()) for p in dets],
        reduced_quartic_sha256=[hashlib.sha256(emit(p).encode()).hexdigest() for p in dets],
        reduced_gcd_degree=gcd_degree, reduced_joint_affine_dimension=affine_dim,
        characteristic_zero_profile_projective_dimension=4,
        exceptional_affine_dimension_upper_bounds=dict(zip(tests, bounds)),
        exceptional_projective_dimension_upper_bounds=dict(zip(tests, (n-2 for n in bounds))),
        scope='Projected normal incidence only. H scale compatibility, transverse lifts and tensor cores untested.',
    )
    print(json.dumps(data, indent=2))


if __name__ == '__main__':
    main()
