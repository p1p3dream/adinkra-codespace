"""Test the complete joined-rank-three projective diagonal cut."""
from itertools import product
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_doublet_carrier_rank4_both_two_nonpure_rankdrop import (
    P, II, X, J, frames, read, reduce, dm, emit, adj,
)


def coordinate_ideal(join, profiles):
    normals = [s.Matrix(X), AUTO*s.Matrix(X)]
    matrices = [dm(s.Matrix.hstack(*[
        join[4*k:4*k+4, 4*j:4*j+4]*profiles[i][j]*normals[i]
        for i in (0, 1) for j in (0, 1)
    ])) for k in (0, 1)]
    h = [adj(m) for m in matrices]
    gens = [m.det() for m in matrices]
    prof = [[dm(t) for t in a] for a in profiles]
    zero = dm(s.zeros(1, 4))
    for a, b in product(range(4), repeat=2):
        e = h[0].extract([a], range(4)).hstack(zero).vstack(
            zero.hstack(h[1].extract([b], range(4))))*dm(join)
        tables = [(e.extract(range(2), range(4))*prof[i][0]).vstack(
            e.extract(range(2), range(4, 8))*prof[i][1]) for i in (0, 1)]
        gl, gr = [m.extract(range(4), range(2)) for m in tables]
        gens.append(gl.hstack(gr.extract([2, 3, 0, 1], range(2))).det())
    return gens


def atlas(gens):
    code = f'ring r={P},({",".join(map(str, X))}),dp;short=0;option(redSB);\n'
    code += 'ideal j='+','.join(emit(g) for g in gens)+';\n'
    code += 'ideal ri=j,x3; print(dim(std(ri)));\n'
    code += f'ideal ja=subst(j,x3,1);ring a={P},(x0,x1,x2),dp;'
    code += 'ideal ja=imap(r,ja);ideal g=std(ja);print(vdim(g));\n'
    code += f'ring l={P},(x0,x1,x2),lp;short=0;'
    code += 'ideal il=fglm(a,g);print(size(il));print(il);quit;\n'
    ans = subprocess.run(['Singular', '-q'], input=code, text=True,
                         capture_output=True, check=True)
    lines = ans.stdout.splitlines()
    assert not ans.stderr.strip() and len(lines) == 6, (ans.stdout, ans.stderr)
    assert lines[:3] == ['0', '96', '3'], lines[:3]
    v = X[2]
    g = s.Poly(s.sympify(lines[3].rstrip(',')), v, modulus=P).monic()
    xs = []
    for k, line in zip((1, 0), lines[4:]):
        e = s.sympify(line.rstrip(','))
        f = -s.Poly(e.subs(X[k], 0), v, modulus=P)
        assert e == X[k]-f.as_expr()
        xs.append(f)
    assert g.degree() == 96 and g.gcd(g.diff()).is_one
    return g, xs[1], xs[0]


def consistency(q, x0, x1, join, profiles, corrections):
    """Unit pivots and scale determinant in one residual field."""
    v = X[2]

    def el(a):
        return s.Poly(a, v, modulus=P).rem(q)

    z, o = el(0), el(1)

    def mat(m):
        return [[el(a) for a in row] for row in m.tolist()]

    def tr(a):
        return list(map(list, zip(*a)))

    def mul(a, b):
        return [[sum((u*v for u, v in zip(row, col)), z).rem(q)
                 for col in zip(*b)] for row in a]

    def scale(a, c):
        return [[(x*c).rem(q) for x in row] for row in a]

    def coeff(a):
        return list(map(int, a.all_coeffs()))

    def echelon(a):
        a = [r.copy() for r in a]
        cols, perm = [], list(range(len(a)))
        d = o
        for j in range(len(a[0])):
            r = len(cols)
            k = next((k for k in range(r, len(a)) if a[k][j]), None)
            if k is None:
                continue
            a[r], a[k] = a[k], a[r]
            perm[r], perm[k] = perm[k], perm[r]
            cols.append(j)
            d = (d*a[r][j]).rem(q)
            a[r] = scale([a[r]], a[r][j].invert(q))[0]
            for i in range(len(a)):
                if i != r and a[i][j]:
                    c = a[i][j]
                    a[i] = [(u-c*w).rem(q) for u, w in zip(a[i], a[r])]
            if len(cols) == len(a):
                break
        return a, cols, perm[:len(cols)], d

    def line(a):
        r, cols, rows, d = echelon(a)
        assert len(cols) == len(a[0])-1
        j = next(j for j in range(len(a[0])) if j not in cols)
        w = [z]*len(a[0])
        w[j] = o
        for i, k in enumerate(cols):
            w[k] = -r[i][j]
        assert all(not row[0] for row in mul(a, tr([w])))
        return w, [rows, cols, coeff(d)]

    a = [[x0.rem(q)], [x1.rem(q)], [el(v)], [o]]
    n = [a, mul(mat(AUTO), a)]
    responses, response_minors = [], []
    for k in (0, 1):
        columns = [tr(mul(mat(join[4*k:4*k+4, 4*j:4*j+4]*profiles[i][j]), n[i]))[0]
                   for i in (0, 1) for j in (0, 1)]
        h, minor = line(columns)
        responses.append(h)
        response_minors.append(minor)
    hl, hr = responses
    e = mul([hl+[z]*4, [z]*4+hr], mat(join))
    graphs, amps, invisible, middle_pivots = [], [], [], []
    for i in (0, 1):
        rows = sum([mul([u[4*j:4*j+4] for u in e], mat(profiles[i][j]))
                    for j in (0, 1)], [])
        if i:
            rows = rows[2:]+rows[:2]
        assert all(not row[0] for row in mul(rows, n[i]))
        graphs.append([row[:2] for row in rows])
        direction = [-n[i][3][0], n[i][2][0]]
        j = next(j for j in (0, 1) if direction[j])
        middle_pivots.append([j, coeff(direction[j])])
        direction = scale([direction], direction[j].invert(q))[0]
        amps.append(mul([[row[2+j]] for row in rows], [responses[i]]))
        dev = [[z, z], [z, z]]
        dev[i] = direction
        invisible.append(sum([mul(dev, mat(corrections[i][k]))
                              for k in ((1, 0) if i else (0, 1))], []))
    t = [u+w for u, w in zip(*graphs)]
    ell, graph_minor = line(tr(t))
    v_t, graph_right_minor = line(t)
    u = [row[0] for row in mul(graphs[0], tr([v_t[:2]]))]
    u_partner = [row[0] for row in mul(graphs[1], tr([v_t[2:]]))]
    assert all(not (a+b).rem(q) for a, b in zip(u, u_partner))
    common_det = (u[0]*u[3]-u[1]*u[2]).rem(q)
    assert common_det
    # ell(Y_R-Y_L) with columns ordered s_L,t_L,s_R,t_R.
    m = tr([mul([ell], a)[0] for a in (
        scale(amps[0], -o), invisible[0], amps[1], scale(invisible[1], -o)
    )])
    _, cols, rows, d = echelon(m)
    assert len(cols) == 4 and d
    return dict(factor=coeff(q), response_minors=response_minors,
                middle_pivots=middle_pivots, graph_minor=graph_minor,
                graph_right_minor=graph_right_minor,
                common_direction_reshape_det=coeff(common_det),
                scale_minor=[rows, cols, coeff(d)])


def main():
    _, rh = read('p05_doublet_carrier_rank4_both_two_nonpure_rankdrop-20261202.json',
                 'd03353439b6b7a125c40a61632dc5af785d940d251c4e05a2da80dc118e7ed09')
    assert s.isprime(P) and II*II % P == P-1 and AUTO.det() % P
    j = J.applyfunc(reduce)
    f = [[m.applyfunc(reduce) for m in row] for row in frames]
    c = [[m.applyfunc(reduce) for m in row] for row in Dlt]
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :]).applyfunc(reduce)
    kernel = DomainMatrix.from_Matrix(tn).convert_to(s.GF(P)).nullspace().to_Matrix().T % P
    assert kernel.shape == (8, 2) and ((tn*kernel) % P).is_zero_matrix
    _, piv = DomainMatrix.from_Matrix(kernel.T).convert_to(s.GF(P)).rref()
    kernel = kernel*kernel[list(piv), :].inv_mod(P) % P
    jac = int(kernel[:4, :].row_join(kernel[4:, :]).det()) % P
    assert jac
    g, x0, x1 = atlas(coordinate_ideal(j, f))
    factors = g.factor_list()[1]
    assert [(q.degree(), m) for q, m in factors] == [(5, 1), (5, 1), (13, 1), (73, 1)]
    cases = [consistency(q, x0, x1, j, f, c) for q, _ in factors]
    print(json.dumps(dict(
        input=rh, prime=P, i_image=II, tn_halves_join_det=jac, infinity_empty=True, affine_length=96,
        eliminant=list(map(int, g.all_coeffs())), x0_of_x2=list(map(int, x0.all_coeffs())),
        x1_of_x2=list(map(int, x1.all_coeffs())), cases=cases,
        scope='Joined rank three and the adjacent rank-four boundary on the diagonal; rank-four interior untested.',
    ), indent=2))


if __name__ == '__main__':
    main()
