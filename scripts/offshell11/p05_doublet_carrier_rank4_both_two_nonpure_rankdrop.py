"""Whole diagonal tests of graph and physical-profile rank-drop incidence."""
from itertools import product
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_doublet_carrier_rank4_both_two_nonpure_normals import P, II, X, reduce, minors
from p05_six_rank_four_tn_free_one_pure_curve import J, frames, read

R = s.GF(P).poly_ring(*X)


def dm(a):
    return DomainMatrix.from_Matrix(a).convert_to(R).to_dense()


def emit(a):
    return str(R.to_sympy(a)).replace(' ', '').replace('**', '^')


def adj(a):
    return DomainMatrix.from_list([
        [(-1)**(i+j)*a.extract([k for k in range(4) if k != j],
                                [k for k in range(4) if k != i]).det()
         for j in range(4)] for i in range(4)
    ], R)


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_cut-20261202.json',
                 '4bc0fbe77d549a0121fee26c6a7ceddafabb23d34f3eb83bcbf3634352a6a8d0')
    assert s.isprime(P) and II**2 % P == P-1 and AUTO.det() % P
    n = [s.Matrix(X), AUTO*s.Matrix(X)]
    prof = [[m.applyfunc(reduce) for m in row] for row in frames]
    j0 = J.applyfunc(reduce)
    j1 = dm(j0)
    mats = [dm(s.Matrix.hstack(*[
        j0[4*k:4*k+4, 4*j:4*j+4]*prof[i][j]*n[i]
        for i in (0, 1) for j in (0, 1)
    ])) for k in (0, 1)]
    h = [adj(m) for m in mats]
    assert all(a*m == dm(s.eye(4))*m.det() for a, m in zip(h, mats))
    p = [[dm(t) for t in row] for row in prof]
    code = f'ring r={P},({",".join(map(str, X))}),dp; option(redSB);\n'
    code += '\n'.join(f'poly f{i}={emit(m.det())};' for i, m in enumerate(mats))+'\n'
    tests = {name: ['f0', 'f1'] for name in (
        'graph_left_at_most_one', 'graph_right_at_most_one',
        'profile_left_at_most_two', 'profile_right_at_most_two',
        'joined_graph_at_most_three', 'joined_graph_at_most_two',
    )}
    for a, b in product(range(4), repeat=2):
        zero = dm(s.zeros(1, 4))
        e = h[0].extract([a], range(4)).hstack(zero).vstack(
            zero.hstack(h[1].extract([b], range(4))))*j1
        t = [(e.extract(range(2), range(4))*p[k][0]).vstack(
            e.extract(range(2), range(4, 8))*p[k][1]) for k in (0, 1)]
        g = [u.extract(range(4), range(2)) for u in t]
        joined = g[0].hstack(g[1].extract([2, 3, 0, 1], range(2)))
        groups = [*map(lambda u: minors(u, 2), g), *map(lambda u: minors(u, 3), t),
                  [joined.det()], minors(joined, 3)]
        for gens, group in zip(tests.values(), groups):
            gens.extend(emit(v) for v in group if v)
    for i, name in enumerate(('left', 'right')):
        tests[f'response_{name}_at_most_two'] = [
            f'f{1-i}', *map(emit, minors(mats[i], 3))]
        tests[f'middle_{name}_zero'] = ['f0', 'f1', *map(str, n[i][2:])]
    code += 'print(dim(std(ideal(f0,f1))));\n'
    for k, gens in enumerate(tests.values()):
        code += f'ideal a{k}={",".join(dict.fromkeys(gens))}; print(dim(std(a{k})));\n'
    ans = subprocess.run(['Singular', '-q'], input=code+'quit;\n',
                         capture_output=True, text=True, check=True)
    assert not ans.stderr.strip(), ans.stderr
    diag_dim, *dims = map(int, ans.stdout.split())
    assert diag_dim == 2 and dims == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0], ans.stdout
    print(json.dumps(dict(
        input=ah, prime=P, i_image=II, adjugate_row_pairs=16,
        reduced_diagonal_profile_affine_dimension=diag_dim,
        reduced_exception_affine_dimensions=dict(zip(tests, dims)),
        scope='Projective normal diagonal. Empty closed restrictions lift and bound global normal images.',
    ), indent=2))


if __name__ == '__main__':
    main()
