"""Two exact Hensel H witnesses and their transverse obstructions, fixed c=0."""
from itertools import combinations, permutations
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat, Dlt, Hn, MB, mu
from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_six_rank_four_tn_free_one_pure_curve import J, frames, OUT, read

P = 13
SEEDS = (
    dict(param=[2, 6, 10, 5],
         response_pivots=[([0, 1, 2], [0, 1, 2], 3), ([1, 0, 2], [0, 1, 2], 3)],
         scale_pivots=([0, 3, 2], [0, 1, 2], 3), alpha=3),
    dict(param=[3, 10, 12, 6],
         response_pivots=[([0, 2, 1], [0, 1, 2], 3), ([0, 2, 1], [0, 1, 2], 3)],
         scale_pivots=([1, 0, 2], [0, 1, 2], 3), alpha=6),
)


class Jet:
    mod = P

    def __init__(self, a, b=None):
        self.a = int(a) % self.mod
        self.b = np.zeros(4, dtype=np.int64) if b is None else np.array(b, dtype=np.int64) % self.mod

    def __add__(self, q):
        q = q if isinstance(q, Jet) else Jet(q)
        return Jet(self.a+q.a, self.b+q.b)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.a, -self.b)

    def __sub__(self, q):
        return self+-q

    def __rsub__(self, q):
        return -self+q

    def __mul__(self, q):
        q = q if isinstance(q, Jet) else Jet(q)
        return Jet(self.a*q.a, self.a*q.b+q.a*self.b)

    __rmul__ = __mul__

    def inverse(self):
        assert self.a % P
        v = pow(self.a, -1, self.mod)
        return Jet(v, -v*v*self.b)

    def __truediv__(self, q):
        return self*(q if isinstance(q, Jet) else Jet(q)).inverse()


def arr(a):
    return np.array(a, dtype=object)


def value(a):
    return np.vectorize(lambda x: x.a if isinstance(x, Jet) else int(x) % Jet.mod,
                        otypes=[np.int64])(a)


def det(m):
    n = len(m)
    ans = Jet(0)
    for seq in permutations(range(n)):
        d = Jet((-1)**sum(seq[j] > seq[k] for j in range(n) for k in range(j+1, n)))
        for i, j in enumerate(seq):
            d *= m[i, j]
        ans += d
    return ans


def inverse(m):
    r = np.column_stack((m, np.eye(len(m), dtype=np.int64))).astype(object)
    d = Jet(1)
    for j in range(len(m)):
        k = next(k for k in range(j, len(m)) if value(r[k:k+1, j])[0] % P)
        if k != j:
            r[[j, k]] = r[[k, j]]
            d = -d
        p = r[j, j] if isinstance(r[j, j], Jet) else Jet(r[j, j])
        d *= p
        r[j] = [u/p if isinstance(u, Jet) else Jet(u)/p for u in r[j]]
        for k in range(len(m)):
            if k != j:
                r[k] = r[k]-r[k, j]*r[j] if not isinstance(r[k, j], Jet) else r[k]-r[j]*r[k, j]
    return r[:, len(m):], d


def line(m, spec):
    rows, cols, free = spec
    inv, d = inverse(m[np.ix_(rows, cols)])
    h = arr([Jet(0)]*4)
    h[free] = Jet(1)
    h[cols] = (-inv @ m[rows, free:free+1]).flatten()
    return h, d


def rr(a):
    r = np.array(a, dtype=np.int64) % P
    rows, cols, d = list(range(len(r))), [], 1
    for j in range(r.shape[1]):
        i = len(cols)
        k = next((k for k in range(i, len(r)) if r[k, j]), None)
        if k is None:
            continue
        r[[i, k]] = r[[k, i]]
        rows[i], rows[k] = rows[k], rows[i]
        cols.append(j)
        v = int(r[i, j])
        d = d*v % P
        r[i] = r[i]*pow(v, -1, P) % P
        for k in range(len(r)):
            if k != i:
                r[k] = (r[k]-r[k, j]*r[i]) % P
        if len(cols) == len(r):
            break
    return r, [rows[:len(cols)], cols, d]


def constants(mod):
    Jet.mod = mod
    root, p = 5, P
    while p < mod:
        root += p*(-((root*root+1)//p)*pow(2*root, -1, P) % P)
        p *= P
    assert (root*root+1) % mod == 0

    def scalar(x):
        a, b = x.as_real_imag()

        def rat(y):
            n, d = map(int, y.as_numer_denom())
            return n*pow(d, -1, mod)

        return (rat(a)+root*rat(b)) % mod

    def red(m):
        return np.array(m.applyfunc(scalar).tolist(), dtype=np.int64)

    j = red(J)
    prof = [[red(m) for m in t] for t in frames]
    correction = [[red(m) for m in t] for t in Dlt]
    base = [[red(m) for m in t] for t in Hn]
    tn = np.column_stack([m[6:12, :] for m in base[0]])
    _, piv = rr(tn)
    col = piv[1]
    free = [k for k in range(8) if k not in col]
    ti, tn_det = inverse(tn[:, col])
    assert len(free) == 2
    right = np.zeros((8, 2), dtype=np.int64)
    right[col] = value(-ti @ tn[:, free])
    right[free] = np.eye(2, dtype=np.int64)
    assert not np.any(tn @ right % mod)
    return dict(mod=mod, i_image=root, join=j, profiles=prof, corr=correction,
                base=base, tn=tn, cols=col, tn_inv=value(ti), tn_det=tn_det.a,
                right=right, middle=[red(m) for m in Bmat],
                raw_middle=[[red(m) for m in t] for t in MB], mu=red(mu))


def chart(c, p, seed):
    x1, x2, x3, y3 = [Jet(v, row) for v, row in zip(p, np.eye(4, dtype=np.int64))]
    n = arr([[Jet(1), x1, x2, x3], [Jet(1), x1+1+x2*y3, x2+2+x3*y3, y3]])
    join, pf = c['join'], c['profiles']
    matrices = [arr([(join[4*k:4*k+4, 4*j:4*j+4] @ pf[i][j] % c['mod']) @ n[i]
                     for i in (0, 1) for j in (0, 1)]).T for k in (0, 1)]
    h, h_piv = [], []
    for m, sp in zip(matrices, seed['response_pivots']):
        a, d = line(m.T, sp)
        h.append(a)
        h_piv.append(d.a)
    e = arr([list(h[0])+[Jet(0)]*4, [Jet(0)]*4+list(h[1])]) @ join
    graphs, amps, invisible, mid_piv, dirs, profiles = [], [], [], [], [], []
    for i in (0, 1):
        order = (1, 0) if i else (0, 1)
        t = np.concatenate([e[:, 4*j:4*j+4] @ pf[i][j] for j in order])
        profiles.append(t)
        graphs.append(t[:, :2])
        z = arr([-n[i, 3], n[i, 2]])
        d = z[0]
        mid_piv.append(d.a)
        z = arr([v/d for v in z])
        dirs.append(z)
        amps.append(np.outer(t[:, 2], h[i]))
        zz = arr([[Jet(0)]*2, [Jet(0)]*2])
        zz[i] = z
        invisible.append(np.concatenate([zz @ c['corr'][i][j] for j in order]))
    t = np.column_stack(graphs)
    ti, td = inverse(t)
    q0 = graphs[0] @ ti[:2]
    q1 = np.eye(4, dtype=np.int64)-q0

    def tn(m):
        return (np.concatenate([m[:2], m[2:]], axis=1) @ c['right']).flatten()

    smat = np.column_stack([tn(q @ v) for q, v in zip(
        (q1, q1, q0, q0), (amps[0], -invisible[0], amps[1], -invisible[1]))])
    w, d = line(smat, seed['scale_pivots'])
    f = [det(matrices[0]), det(matrices[1]), det(smat), w[0]*w[1]-w[2]*w[3]]
    return dict(eq=f, normals=n, h=h, physical=e, ti=ti, td=td.a, h_piv=h_piv,
                middle_piv=mid_piv, scale_piv=d.a, smat=smat, w=w, dirs=dirs,
                graphs=graphs, amps=amps, invisible=invisible, profile=profiles)


def interpret(c, k, alpha):
    mod = c['mod']
    w = alpha*value(k['w']) % mod
    assert w[0]*w[1] % mod == w[2]*w[3] % mod == 1
    vv = [v*w[2*i]-u*w[2*i+1] for i, (v, u) in enumerate(zip(k['amps'], k['invisible']))]
    g = k['ti'] @ (vv[1]-vv[0])
    gamma = np.array([value(g[:2]), value(-g[2:])])
    o = value(k['graphs'][0] @ gamma[0]+vv[0])
    assert np.array_equal(o, value(k['graphs'][1] @ gamma[1]+vv[1]))
    tn_join = np.concatenate([o[:2], o[2:]], axis=1)
    tn = tn_join[:, c['cols']] @ c['tn_inv'] % mod
    assert np.array_equal(tn @ c['tn'] % mod, tn_join)
    return dict(normal=value(k['normals']).tolist(), response=value(k['h']).tolist(),
                tn=tn.tolist(), gamma=gamma.tolist(), scales=w.tolist(),
                directions=value(k['dirs']).tolist())


def transverse(c, k, w):
    n, gam, hh = [np.array(w[key]) for key in ('normal', 'gamma', 'response')]
    sr = w['scales'][::2]

    def literal(m, x):
        v = np.zeros(16, dtype=np.int64)
        v[OUT], v[4:6], v[6:12] = x[:8], m, x[8:14]
        d = x[14:].reshape(2, 2)
        out = []
        for i in (0, 1):
            for j in (0, 1):
                g = v[12*j+2*i:12*j+2*i+2]
                mr = v @ c['raw_middle'][i][j]
                o = v @ c['base'][i][j]+d[i] @ c['corr'][i][j]
                out.append(np.r_[g, mr] @ n[i])
                out.extend(o-g @ gam[i]-sr[i]*mr[0]*hh[i])
            gm = m if i == 0 else m @ c['mu']
            out.append(np.r_[gm, d[i]] @ n[i])
            out.extend(v @ c['middle'][i]-gm @ gam[i]-sr[i]*d[i, 0]*hh[i])
        return np.array(out) % P

    m0, x0 = np.zeros(2, dtype=np.int64), np.zeros(18, dtype=np.int64)
    a = np.column_stack([literal(m0, x) for x in np.eye(18, dtype=np.int64)])
    translation = np.zeros((2, 18), dtype=np.int64)
    translation[:, :8] = value(k['physical'])
    translation[:, 8:14] = w['tn']
    translation[0, 14:16] = w['scales'][1]*np.array(w['directions'][0]) % P
    translation[1, 16:18] = w['scales'][3]*np.array(w['directions'][1]) % P
    assert not np.any(a @ translation.T % P)
    coeff = rr(a)[1]
    assert len(coeff[1]) == 16
    augmented = []
    for m in np.eye(2, dtype=np.int64):
        pivot = rr(np.column_stack([a, -literal(m, x0)]))[1]
        assert len(pivot[1]) == 17 and pivot[1][-1] == 18
        augmented.append(pivot)
    return dict(coefficient_minor=coeff, augmented_minors=augmented)


def witness(seed):
    c = constants(P)
    p = np.array(seed['param'], dtype=np.int64)
    k = chart(c, p, seed)
    assert all(g.a == 0 for g in k['eq'])
    normal = value(k['normals'])
    ax = np.array(AUTO.tolist(), dtype=np.int64) @ normal[0] % P
    offdiag = rr(np.column_stack([ax, normal[1]]))[1]
    assert len(offdiag[1]) == 2
    jac = np.array([g.b for g in k['eq']])
    q, minor = inverse(jac)
    assert minor.a
    ji = value(q)
    prof_pivots = [rr(value(t))[1] for t in k['profile']]
    assert all(len(m[1]) == 3 for m in prof_pivots)
    slot_pivots = [rr(np.column_stack([c['profiles'][i][j] @ value(k['normals'])[i]
                                     for i in (0, 1)]))[1] for j in (0, 1)]
    assert [len(m[1]) for m in slot_pivots] in ([2, 1], [2, 2])

    tests = []
    for alpha in (seed['alpha'], -seed['alpha']):
        w = interpret(c, k, alpha)
        tests.append(dict(alpha=alpha % P, **w, transverse=transverse(c, k, w)))
    a = seed['alpha']
    lifts = []
    for p0 in (P, P*P):
        c1 = constants(p0*P)
        k1 = chart(c1, p, seed)
        f = np.array([u.a for u in k1['eq']])
        assert not np.any(f % p0)
        p += p0*(-ji @ (f//p0) % P)
        k1 = chart(c1, p, seed)
        assert all(u.a == 0 for u in k1['eq'])
        w = value(k1['w'])
        b = int(w[0]*w[1])
        u = (a*a*b-1) % (p0*P)
        assert not u % p0
        a += p0*(-(u//p0)*pow(2*a*b, -1, P) % P)
        higher_slot_minors = []
        for j in (0, 1):
            b = np.column_stack([c1['profiles'][i][j] @ value(k1['normals'])[i]
                                 for i in (0, 1)]) % (p0*P)
            mm = [(r, s, int(b[r, 0]*b[s, 1]-b[r, 1]*b[s, 0]) % (p0*P))
                  for r, s in combinations(range(4), 2)]
            higher_slot_minors.append(next((list(v) for v in mm if v[2]), None))
        lifts.append(dict(modulus=p0*P, i_image=c1['i_image'], parameter=p.tolist(),
                          alpha=a, physical_slot_minors=higher_slot_minors,
                          **interpret(c1, k1, a)))

    assert all(lifts[-1]['physical_slot_minors'])
    return dict(
        residue=seed, off_diagonal_minor=offdiag, jacobian=jac.tolist(), jacobian_det=minor.a,
        response_pivots=k['h_piv'], middle_pivots=k['middle_piv'], joined_graph_det=k['td'],
        scale_pivot=k['scale_piv'], projective_scales=value(k['w']).tolist(), tn_pivot=c['tn_det'],
        profile_rank_minors=prof_pivots, physical_slot_minors=slot_pivots,
        scale_branches=tests, hensel_digits=lifts,
    )


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_rank4_reciprocal-20261202.json',
                 '0abb72bca773474b514e7dc10e386f85846cd37eff61f47c6f3a95f8a85eb203')
    out = [witness(seed) for seed in SEEDS]
    print(json.dumps(dict(
        input=ah, prime=P, i_image=5,
        sections=['x0*y1-x1*y0-x0*y0-x2*y3', 'x0*y2-x2*y0-2*x0*y0-x3*y3'],
        normalized_chart='x0=y0=1', parameter_names=['x1', 'x2', 'x3', 'y3'],
        witnesses=out,
        scope='Two proper-cut characteristic-zero H witnesses, both signs pre-metric obstructed transversely. The feasible normal closure has dimension two.',
    ), indent=2))


if __name__ == '__main__':
    main()
