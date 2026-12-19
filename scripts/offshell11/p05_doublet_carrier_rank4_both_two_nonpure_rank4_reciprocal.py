"""Exclude the closed reciprocal incidence on the full normal diagonal."""
import json
import re
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_doublet_carrier_rank4_both_two_nonpure_rankdrop import P, II, X, J, frames, read, reduce
from p05_doublet_carrier_rank4_both_two_nonpure_rank4_divisor import program

V = X[2]


def parse(text):
    """Read Singular's short=0 univariate polynomial without expression expansion."""
    terms = {}
    for t in re.findall(r'[+-]?[^+-]+', text.replace(' ', '').rstrip(',')):
        sign = -1 if t.startswith('-') else 1
        t = t.lstrip('+-')
        match = re.fullmatch(r'(?:(\d+)\*?)?x2(?:\^(\d+))?', t)
        if match:
            a, b = match.groups()
            deg, val = int(b or 1), int(a or 1)
        else:
            deg, val = 0, int(t)
        assert (deg,) not in terms
        terms[(deg,)] = sign*val
    return s.Poly.from_dict(terms, V, modulus=P)


def coeff(p):
    return list(map(int, p.all_coeffs()))


def run(code):
    ans = subprocess.run(['Singular', '-q'], input=code, text=True,
                         capture_output=True, check=True)
    assert not ans.stderr.strip(), ans.stderr
    return ans.stdout.splitlines()


def atlas():
    code = program() + """
poly delta=reduce(det(S),qb);
ring base_projective=1009,(x0,x1,x2,x3),dp;short=0;option(redSB);
ideal F0=imap(r,F);poly D0=imap(Q,delta);
ideal B=F0,D0; B=std(B);
ideal Bi=B,x3+x0+3*x1+5*x2; print(dim(std(Bi)));
ideal Ba=subst(B,x3,1-x0-3*x1-5*x2);
ring base_affine=1009,(x0,x1,x2),dp;short=0;option(redSB);
ideal Ba=imap(base_projective,Ba);ideal g=std(Ba);print(vdim(g));
LIB "primdec.lib"; ideal rg=std(radical(g)); print(vdim(rg));
ring lex_chart=1009,(x0,x1,x2),lp;short=0;
ideal gl=fglm(base_affine,rg);print(size(gl));print(gl);quit;
"""
    lines = run(code)
    assert len(lines) == 7 and lines[:4] == ['0', '992', '555', '3'], lines[:6]
    univar = lines[4].rstrip(',')
    g = parse(univar).monic()
    assert g.degree() == 555 and g.gcd(g.diff()).is_one
    xs = []
    for name, line in zip(('x1', 'x0'), lines[5:]):
        assert line.startswith(name) and line[len(name)] in '+-'
        xs.append(-parse(line[len(name):]))
    fac = run(f'ring R={P},(x2),dp;short=0;poly p={univar};'
              'list F=factorize(p);ideal I=F[1];print(size(I));print(I);print(F[2]);quit;')
    n = int(fac[0])
    assert n == 35 and len(fac) == 2*n+1
    unit, *factors = map(parse, fac[1:n+1])
    assert unit.degree() == 0 and all(int(k.strip().rstrip(',')) == 1 for k in fac[n+1:])
    assert all(q.is_monic and q.degree() > 0 for q in factors)
    product = s.Poly(1, V, modulus=P)
    for q in factors:
        product *= q
    assert product == g
    return g, xs[1], xs[0], factors


class Field:
    def __init__(self, q):
        self.q = q
        self.z = self.el(0)
        self.o = self.el(1)

    def el(self, a):
        return s.Poly(a, V, modulus=P).rem(self.q)

    def mat(self, m):
        return [[self.el(v) for v in row] for row in m.tolist()]

    def mul(self, a, b):
        return [[sum((x*y for x, y in zip(row, col)), self.z).rem(self.q)
                 for col in zip(*b)] for row in a]

    def times(self, a, k):
        return [[(v*k).rem(self.q) for v in row] for row in a]

    def echelon(self, a):
        r = [row.copy() for row in a]
        cols, perm = [], list(range(len(a)))
        d = self.o
        for j in range(len(a[0])):
            i = len(cols)
            k = next((k for k in range(i, len(a)) if r[k][j]), None)
            if k is None:
                continue
            r[i], r[k] = r[k], r[i]
            perm[i], perm[k] = perm[k], perm[i]
            cols.append(j)
            d = (d*r[i][j]).rem(self.q)
            r[i] = self.times([r[i]], r[i][j].invert(self.q))[0]
            for k in range(len(a)):
                if k != i and r[k][j]:
                    b = r[k][j]
                    r[k] = [(x-b*y).rem(self.q) for x, y in zip(r[k], r[i])]
            if len(cols) == len(a):
                break
        return r, [perm[:len(cols)], cols, coeff(d)]

    def null_line(self, r, pivot_cols):
        assert len(pivot_cols) == len(r[0])-1
        j = next(j for j in range(len(r[0])) if j not in pivot_cols)
        h = [self.z]*len(r[0])
        h[j] = self.o
        for i, k in enumerate(pivot_cols):
            h[k] = -r[i][j]
        return h


def tr(a):
    return list(map(list, zip(*a)))


def test_field(q, x0, x1, j0, prof, corr, nk):
    f = Field(q)
    z, o = f.z, f.o
    a = [[x0.rem(q)], [x1.rem(q)], [f.el(V)], [(o-x0-3*x1-5*f.el(V)).rem(q)]]
    n = [a, f.mul(f.mat(AUTO), a)]
    response, response_pivots = [], []
    for k in (0, 1):
        m = [tr(f.mul(f.mat(j0[4*k:4*k+4, 4*j:4*j+4]*prof[i][j]), n[i]))[0]
             for i in (0, 1) for j in (0, 1)]
        rows, pivot = f.echelon(m)
        h = f.null_line(rows, pivot[1])
        assert all(not row[0] for row in f.mul(m, tr([h])))
        response.append(h)
        response_pivots.append(pivot)
    hl, hr = response
    e = f.mul([hl+[z]*4, [z]*4+hr], f.mat(j0))
    graphs, amps, inc, middle_pivots = [], [], [], []
    for i in (0, 1):
        rows = sum([f.mul([u[4*j:4*j+4] for u in e], f.mat(prof[i][j]))
                    for j in (0, 1)], [])
        order = (1, 0) if i else (0, 1)
        if i:
            rows = rows[2:]+rows[:2]
        assert all(not row[0] for row in f.mul(rows, n[i]))
        graphs.append([row[:2] for row in rows])
        direction = [-n[i][3][0], n[i][2][0]]
        j = next(j for j in (0, 1) if direction[j])
        middle_pivots.append([j, coeff(direction[j])])
        direction = f.times([direction], direction[j].invert(q))[0]
        amps.append(f.mul([[row[2+j]] for row in rows], [response[i]]))
        dev = [[z, z], [z, z]]
        dev[i] = direction
        inc.append(sum([f.mul(dev, f.mat(corr[i][k])) for k in order], []))
    t = [a+b for a, b in zip(*graphs)]
    rows, graph_pivot = f.echelon([row+identity for row, identity in zip(t, f.mat(s.eye(4)))])
    assert graph_pivot[1] == [0, 1, 2, 3], graph_pivot
    pro = f.mul(graphs[0], [row[4:] for row in rows[:2]])
    other = [[(u-w).rem(q) for u, w in zip(a, b)] for a, b in zip(f.mat(s.eye(4)), pro)]

    def tn(out):
        return sum(f.mul([out[0]+out[2], out[1]+out[3]], f.mat(nk)), [])

    cols = [tn(f.mul(q0, y)) for q0, y in zip(
        [other, other, pro, pro], [amps[0], f.times(inc[0], -o), amps[1], f.times(inc[1], -o)]
    )]
    m = tr(cols)
    rows, scale_pivot = f.echelon(m)
    rank = len(scale_pivot[1])
    rec = None
    if rank == 3:
        a, b, c, d = f.null_line(rows, scale_pivot[1])
        rec = (a*b-c*d).rem(q)
        assert rec
    else:
        assert rank == 4
    return dict(
        factor=coeff(q), response_pivots=response_pivots, middle_pivots=middle_pivots,
        graph_pivot=graph_pivot, scale_pivot=scale_pivot, scale_rank=rank,
        reciprocal_residual=coeff(rec) if rec is not None else None,
    )


def main():
    _, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_rank4_divisor-20261202.json')
    assert s.isprime(P) and II*II % P == P-1 and AUTO.det() % P
    j0 = J.applyfunc(reduce)
    prof = [[v.applyfunc(reduce) for v in row] for row in frames]
    corr = [[v.applyfunc(reduce) for v in row] for row in Dlt]
    t = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :]).applyfunc(reduce)
    nk = DomainMatrix.from_Matrix(t).convert_to(s.GF(P)).nullspace().to_Matrix().T % P
    _, pc = DomainMatrix.from_Matrix(nk.T).convert_to(s.GF(P)).rref()
    nk = nk*nk[list(pc), :].inv_mod(P) % P
    assert nk.shape == (8, 2) and ((t*nk) % P).is_zero_matrix
    g, x0, x1, factors = atlas()
    cases = [test_field(q, x0, x1, j0, prof, corr, nk) for q in factors]
    counts = {r: sum(len(c['factor'])-1 for c in cases if c['scale_rank'] == r)
              for r in (3, 4)}
    assert counts == {3: 480, 4: 75}, counts
    print(json.dumps(dict(
        input=sh, prime=P, i_image=II, determinant_projective_length=992,
        radical_projective_length=555, infinity_empty=True,
        eliminant=coeff(g), x0_of_x2=coeff(x0), x1_of_x2=coeff(x1),
        residue_degrees_by_scale_rank=counts, cases=cases,
        scope='Closed homogeneous reciprocal obstruction on the projective diagonal. No transverse or metric test.',
    ), indent=2))


if __name__ == '__main__':
    main()
