#!/usr/bin/env python3
"""Exact Cartan H3 at radical count five using a dense orbit, not a dense panel."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

import p05_full32_cartan_boundary_minor as ct

cl = ct.cl
P = 65521
DIM = {2: (7, 11, 4), 3: (5, 10, 6, 1), 4: (1, 3, 2, 0, 0)}
POINT = ct.POINT


def verify_character_counts():
    # The weight coordinates are doubled, encoded without carry over this range.
    enc = lambda x: sum(v*128**i for i,v in enumerate(x))

    def tensor(a, b):
        out = Counter()
        for x,m in a.items():
            for y,n in b.items():
                out[x+y] += m*n
        return out

    us = list(product((1,-1),repeat=4))
    v = [0]+[enc(tuple(s*(i==j) for i in range(4))) for s in (-2,2) for j in range(4)]
    half = [x for x in us if x[0] == 1]
    spin = Counter({enc(tuple(-sum(x[i] for x in half)//2 for i in range(4))):1})
    for x in half:
        spin = tensor(spin,Counter([0,enc(x)]))
    rho = (7,5,3,1)
    terms = []
    for perm in permutations(rho):
        sign = (-1)**sum(perm[i] < perm[j] for i,j in combinations(range(4),2))
        for flip in product((1,-1),repeat=4):
            terms.append((enc(rho)-enc(tuple(a*b for a,b in zip(flip,perm))),sign*prod(flip)))
    sym = [Counter(map(sum,combinations_with_replacement(v,i))) for i in range(5)]
    for j,vals in DIM.items():
        for r,value in enumerate(vals):
            ext = Counter(map(sum,combinations(list(map(enc,us)),5-r)))
            rem = tensor(spin,ext)
            mult = 0
            for i in range(r+1):
                char = tensor(rem,sym[r-i])
                nu = enc(tuple(j+2*(k<i) for k in range(4)))
                mult += (-1)**i*sum(c*char[nu+w] for w,c in terms)
            assert mult == value, (j,r,mult,value)


def clean(x):
    return {k: v for k, v in x.items() if v}


def bracket(a, b):
    out = defaultdict(int)
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            if j == k:
                out[i, l] += c*d
            if i == l:
                out[k, j] -= d*c
    return clean(out)


def compact_lie():
    simple = [{(i, j): c for j, col in enumerate(cols) for i,c in col.items()}
              for cols in cl.pc.label_maps()[:8]]
    gs, piv = [], {}

    def add(g):
        if cl.gram.insert([g.get((i,j),0) for i in range(16) for j in range(16)], piv, P) is not None:
            gs.append(g)

    for g in simple:
        add(g)
    i = 0
    while i < len(gs) and len(gs) < 36:
        for g in simple:
            add(bracket(g, gs[i]))
        i += 1
    assert len(gs) == 36
    return gs


def stabilizer(gs, point):
    rows = defaultdict(lambda: defaultdict(int))
    for k,g in enumerate(gs):
        for (i,j),v in g.items():
            for h,c in point:
                if h%16 == j:
                    rows[i+(h//16)*16][k] += c*v
    for i,c in point:
        rows[i][36+(i<16)] += c
    return cl.exact_kernel(rows, 38)


def stabilizer_actions(gs, ker):
    out = []
    for s in ker:
        cols = [defaultdict(int) for _ in range(16)]
        for a,g in zip(s,gs):
            if a:
                for (i,j),v in g.items():
                    cols[j][i] += a*v
        cols = list(map(clean,cols))
        spin = [{i: 2*c for i,c in cl.pc.spinlift(cols,u).items()} for u in range(256)]
        assert all(c == int(c) for x in spin for c in x.values())
        out.append((cols,spin,s[-2],s[-1]))
    return out


def exterior(m, cols):
    out = defaultdict(int)
    for n,i in enumerate(m):
        for j,c in cols[i].items():
            if j != i and j in m:
                continue
            new = m[:n]+(j,)+m[n+1:]
            out[tuple(sorted(new))] += cl.pc.sign(new)*c
    return clean(out)


def modular_kernel(n, rows):
    piv = {}
    for row in sorted(rows.values(), key=len):
        a = {i:int(v)%P for i,v in row.items() if int(v)%P}
        while a:
            k = min(a)
            v = a[k]
            if k not in piv:
                inv = pow(v,-1,P)
                piv[k] = {i:inv*b%P for i,b in a.items()}
                break
            for i,b in piv[k].items():
                c = (a.get(i,0)-v*b)%P
                if c:
                    a[i] = c
                else:
                    a.pop(i,None)
    free = [i for i in range(n) if i not in piv]
    basis = []
    for i in free:
        v = {i:1}
        for k,row in sorted(piv.items(),reverse=True):
            c = -sum(a*v.get(j,0) for j,a in row.items())%P
            if c:
                v[k] = c
        basis.append(v)
    return free,basis


def small_lift(v):
    for d in range(1,182):
        n = v*d%P
        if n > P//2:
            n -= P
        if abs(n) <= 181:
            return F(n,d)
    raise ValueError(v)


def panel(j,r,w,groups):
    a = j-r
    cols = groups[0 if a and r else (1 if a else 2)]
    weight = tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
    n = 11+r
    words = cl.radical_masks(n)
    basis = [(u,m) for u in range(256) if u.bit_count()%2 == (j-n)%2
             for m in words.get(tuple(x+y for x,y in zip(weight,w[u])),())]
    rows = defaultdict(lambda: defaultdict(int))
    for s,(rad,spin,aa,rr) in enumerate(cols):
        scale = 2*(a*aa+r*rr)
        for k,(u,m) in enumerate(basis):
            for v,c in spin[u].items():
                rows[s,v,m][k] += int(c)
            for q,c in exterior(m,rad).items():
                rows[s,u,q][k] += 2*c
            if scale:
                rows[s,u,m][k] += scale
    rows = {k:clean(v) for k,v in rows.items() if clean(v)}
    free, mod = modular_kernel(len(basis),rows)
    assert len(free) == DIM[j][r]
    val = [{i:small_lift(c) for i,c in z.items()} for z in mod]
    # The modular pivots bound the rational nullity above. The normalized free
    # coordinates and every literal rational stabilizer equation certify equality.
    for v in val:
        assert all(not sum(c*v.get(i,0) for i,c in y.items()) for y in rows.values())
    assert [[v.get(i,0) for i in free] for v in val] == [
        [int(i == k) for i in range(len(free))] for k in range(len(free))]
    return [{(r,*basis[i]):c for i,c in v.items()} for v in val], {
        'degree':j, 'radical_lambda_degree':r, 'weight_space_size':len(basis),
        'stabilizer_equations':len(rows), 'rational_nullity':len(free),
    }


def matrix(columns):
    return {k:{i:x[k] for i,x in enumerate(columns) if k in x}
            for k in sorted(set().union(*columns))}


def rank(rows, width):
    return cl.exact_kernel(rows,width)[0]


def rank_minor(rows, width, want):
    kept = {}
    for k,v in rows.items():
        if rank({**kept,k:v},width) > len(kept):
            kept[k] = v
        if len(kept) == want:
            break
    assert len(kept) == want
    columns = {}
    for i in range(width):
        col = {k:y.get(i,0) for k,y in enumerate(kept.values())}
        if rank({**columns,i:col},want) > len(columns):
            columns[i] = col
        if len(columns) == want:
            break
    m = [[x.get(i,F(0)) for i in columns] for x in kept.values()]
    d = ct.determinant(m)
    assert d
    return {
        'rows':list(kept), 'columns':list(columns),
        'matrix':[[str(x) for x in v] for v in m], 'determinant':str(d),
    }


def main():
    verify_character_counts()
    ct.root_chart(cl.gram.load_gamma())
    gs = compact_lie()
    groups, tangents = [], []
    for point in (POINT, POINT[1:], POINT[:1]):
        n,ker = stabilizer(gs,point)
        tangents.append(n)
        groups.append(stabilizer_actions(gs,ker))
    assert tangents == [16,11,11]
    _,w,*_ = cl.pc.active_data()
    cols, profiles = {}, []
    for j in (2,3):
        cols[j] = []
        for r in range(j+1):
            basis, info = panel(j,r,w,groups)
            cols[j].extend(basis)
            profiles.append(info)
    images = {j:[ct.diff(x,POINT) for x in vals] for j,vals in cols.items()}
    assert all(not ct.diff(y,POINT) for vals in images.values() for y in vals)
    rows = {j:matrix(vals) for j,vals in images.items()}
    r2 = rank(rows[2],22)
    r3, k3 = cl.exact_kernel(rows[3],22)
    assert (r2,r3,len(k3)) == (15,6,16)
    for coefs in k3:
        v = defaultdict(F)
        for c,col in zip(coefs,cols[3]):
            if c:
                for k,d in col.items():
                    v[k] += c*d
        v = clean(v)
        rows23 = matrix([*images[2],v])
        if rank(rows23,23) == 16:
            break
    else:
        raise AssertionError('no nonboundary cycle')
    assert v and not ct.diff(v,POINT)
    receipt = {
        'schema':'p05-full32-cartan-count-five-cohomology-v1',
        'cartan_point':POINT, 'orbit_tangent_ranks':tangents,
        'character_dimensions_by_radical_lambda_degree':DIM,
        'profile_equations':profiles, 'stabilizer_pivot_prime':P,
        'degree_two_rank':r2,'degree_three_rank':r3,
        'degree_two_minor':rank_minor(rows[2],22,r2),
        'degree_three_minor':rank_minor(rows[3],22,r3),
        'nonboundary_cycle_in_degree_three_evaluation_basis':coefs,
        'cycle_augmented_minor':rank_minor(rows23,23,16),
        'cycle_support':len(v),
        'cycle_sha256':sha256(json.dumps([(k,str(c)) for k,c in sorted(v.items())]).encode()).hexdigest(),
        'H3_dimension':1,'H4_dimension':0,
    }
    print(json.dumps(receipt,indent=2))


if __name__ == '__main__':
    main()
