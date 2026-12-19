"""Reject the whole projective normal cut for the paired TN-shift equations."""
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_six_rank_four_tn_free_one_pure_curve import J, frames, read

P, II = 1009, 469
X, Y, W = s.symbols('x y w')
AUTO = s.Matrix([[1, 2, 3, 5], [7, 11, 13, 17],
                 [19, 23, 29, 31], [37, 41, 43, 47]])


def reduce(t):
    a, b = t.as_real_imag()

    def rat(q):
        n, d = map(int, q.as_numer_denom())
        return n * pow(d, -1, P)

    return (rat(a) + II * rat(b)) % P


def emit(e):
    return str(e).replace(' ', '').replace('**', '^')


def scale_test(q, x_of_y, matrices, normals, join, prof, corr, nd):
    """Compute the scale determinant in one residual field."""
    def conv(e):
        return s.Poly(s.sympify(e).subs({X: x_of_y.as_expr(), W: 1}), Y, modulus=P).rem(q)

    z, o = conv(0), conv(1)

    def mat(a):
        return [[conv(a[i, j]) for j in range(a.cols)] for i in range(a.rows)]

    def mul(a, b):
        return [[sum((x*y for x, y in zip(row, col)), z).rem(q)
                 for col in zip(*b)] for row in a]

    def times(a, c):
        return [[(x*c).rem(q) for x in row] for row in a]

    def sub(a, b):
        return [[(x-y).rem(q) for x, y in zip(r, t)] for r, t in zip(a, b)]

    def omit(a, i, j):
        return [r[:j]+r[j+1:] for k, r in enumerate(a) if k != i]

    def det(a):
        if not a:
            return o
        return sum((((-1)**j)*c*det(omit(a, 0, j))
                    for j, c in enumerate(a[0]) if c), z).rem(q)

    def adj(a):
        return [[((-1)**(i+j))*det(omit(a, j, i)) for j in range(len(a))]
                for i in range(len(a))]

    def normalize(row):
        d = next(x for x in row if x)
        return [(x*d.invert(q)).rem(q) for x in row]

    responses, pivots = [], []
    for a in matrices:
        a = mat(a)
        assert not det(a)
        j, row = next((j, row) for j, row in enumerate(adj(a)) if any(row))
        assert all(not v for v in mul([row], a)[0])
        k = next(k for k, u in enumerate(row) if u)
        responses.append(normalize(row))
        pivots.append([j, k, list(map(int, row[k].all_coeffs()))])
    physical = mul([responses[0]+[z]*4, [z]*4+responses[1]], mat(join))

    graphs, amps, invisible = [], [], []
    mid_pivots = []
    for i in (0, 1):
        rows = sum([mul([v[4*j:4*j+4] for v in physical], mat(prof[i][j]))
                    for j in (0, 1)], [])
        if i:
            rows = rows[2:]+rows[:2]
        graphs.append([v[:2] for v in rows])
        n = [conv(u) for u in normals[i]]
        assert all(not row[0] for row in mul(rows, [[a] for a in n]))
        raw = [-n[3], n[2]]
        j = next(j for j in (0, 1) if raw[j])
        mid_pivots.append([j, list(map(int, raw[j].all_coeffs()))])
        amp = [[v[2+j]] for v in rows]  # z_i is normalized to one at j
        amps.append(mul(amp, [responses[i]]))
        diag = [[z, z], [z, z]]
        diag[i] = normalize(raw)
        invisible.append(sum([mul(diag, mat(corr[i][k]))
                              for k in ((1, 0) if i else (0, 1))], []))

    t = [a+b for a, b in zip(*graphs)]
    dt = det(t)
    assert dt
    gl = mul(graphs[0], adj(t)[:2])
    other = sub(times(mat(s.eye(4)), dt), gl)

    def tn(o):
        return sum(mul([o[0]+o[2], o[1]+o[3]], mat(nd)), [])

    # Multiply the TN equations by det T. The t-columns can be negated
    # independently for this homogeneous rank-four test.
    cols = [tn(mul(a, b)) for a, b in zip(
        [other, other, gl, gl], [amps[0], invisible[0], amps[1], invisible[1]])]
    ds = det(list(map(list, zip(*cols))))
    assert ds
    return dict(
        factor=list(map(int, q.all_coeffs())), response_pivots=pivots,
        middle_pivots=mid_pivots, graph_join_det=list(map(int, dt.all_coeffs())),
        scale_det=list(map(int, ds.all_coeffs())),
    )


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_normals-20261202.json',
                 '0dfca60675509510bc577ac7ded6db0f9220f7b01961007343badbdc6db3fbe1')
    assert s.isprime(P) and II*II % P == P-1 and AUTO.det() % P
    prof = [[m.applyfunc(reduce) for m in t] for t in frames]
    join = J.applyfunc(reduce)
    corr = [[c.applyfunc(reduce) for c in a] for a in Dlt]
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :]).applyfunc(reduce)
    mod = s.GF(P)
    rr, pc = DomainMatrix.from_Matrix(tn).convert_to(mod).rref()
    rr = rr.to_Matrix()
    fr = [j for j in range(8) if j not in pc]
    assert len(pc) == 6 and len(fr) == 2
    n = s.zeros(8, 2)
    for i, j in enumerate(pc):
        n[j, :] = -rr[i, fr] % P
    for i, j in enumerate(fr):
        n[j, i] = 1
    assert ((tn*n) % P).is_zero_matrix

    left = s.Matrix([X, Y, W, X+2*Y+3*W])
    normals = [left, AUTO*left]
    matrices = [s.Matrix.hstack(*[
        join[4*k:4*k+4, 4*j:4*j+4]*prof[i][j]*normals[i]
        for i in (0, 1) for j in (0, 1)
    ]) for k in (0, 1)]
    r = mod.poly_ring(X, Y, W)
    pol = [r.to_sympy(DomainMatrix.from_Matrix(m).convert_to(r).to_dense().det())
           for m in matrices]
    code = f'ring r={P},(x,y),lp;option(redSB);short=0;\n'
    code += 'ideal a='+','.join(emit(p.subs(W, 1)) for p in pol)
    code += ';ideal g=std(a); print(vdim(g));print(size(g));print(g);\n'
    code += 'ideal b='+','.join(emit(p.subs({W: 0, Y: 1})) for p in pol)
    code += ';print(std(b));print('+emit(pol[0].subs({X: 1, Y: 0, W: 0}))+');quit;'
    pr = subprocess.run(['Singular', '-q'], input=code, capture_output=True, text=True, check=True)
    assert not pr.stderr.strip(), pr.stderr
    lines = pr.stdout.splitlines()
    assert len(lines) == 6 and lines[:2] == ['16', '2'] and lines[4] == '1'
    infinity_point_value = int(lines[5]) % P
    assert infinity_point_value
    g = s.Poly(s.sympify(lines[2].rstrip(',')), Y, modulus=P).monic()
    h = s.Poly(s.sympify(lines[3]), X, Y, modulus=P)
    x_of_y = -s.Poly(h.as_expr().subs(X, 0), Y, modulus=P)
    assert h.as_expr() == X-x_of_y.as_expr() and g.degree() == 16 and g.gcd(g.diff()).is_one
    cases = [scale_test(q, x_of_y, matrices, normals, join, prof, corr, n)
             for q, m in g.factor_list()[1] if m == 1]
    assert sum(len(q['factor'])-1 for q in cases) == 16
    print(json.dumps(dict(
        input=ah, prime=P, i_image=II, normal_transport=[list(map(int, row)) for row in AUTO.tolist()],
        left_cut='x3=x0+2*x1+3*x2', residual_length=16,
        infinity_affine_ideal_unit=True, infinity_corner_value=infinity_point_value,
        eliminant=list(map(int, g.all_coeffs())), x_of_y=list(map(int, x_of_y.all_coeffs())),
        fields=cases, scope='Whole projective diagonal cut fails H; not a uniform profile exclusion.',
    ), indent=2))


if __name__ == '__main__':
    main()
