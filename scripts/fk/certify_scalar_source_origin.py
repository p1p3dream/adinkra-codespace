#!/usr/bin/env python3
"""Exact quadratic source-gauge presentation and transverse-vector redundancies."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path


Z = (F(0), F(0))
ONE = (F(1), F(0))
NEG = (F(-1), F(0))
HALF = (F(1, 2), F(0))
PRIME = 65537
I = 256


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def times(a, k):
    return a[0]*k, a[1]*k


def inv(a):
    x, y = a
    d = x*x+y*y
    assert d
    return x/d, -y/d


def add(dst, k, v):
    if v != Z:
        z = plus(dst.get(k, Z), v)
        if z == Z:
            dst.pop(k, None)
        else:
            dst[k] = z


def axpy(dst, src, s=ONE):
    for k, z in src.items():
        add(dst, k, mul(z, s))


def enc(z):
    return [z[0].numerator, z[0].denominator, z[1].numerator, z[1].denominator]


def parse(r):
    return F(r[0], r[1]), F(r[2], r[3])


def res(z):
    return sum(v.numerator*pow(v.denominator, -1, PRIME)*k
               for v, k in zip(z, (1, I))) % PRIME


def inverse(rows):
    n = len(rows)
    a = [list(r) + [ONE if i == j else Z for j in range(n)] for i, r in enumerate(rows)]
    for j in range(n):
        k = next(k for k in range(j, n) if a[k][j] != Z)
        a[j], a[k] = a[k], a[j]
        scale = inv(a[j][j])
        a[j] = [mul(v, scale) for v in a[j]]
        for k in range(n):
            if k == j or a[k][j] == Z:
                continue
            s = a[k][j]
            a[k] = [plus(u, neg(mul(s, v))) for u, v in zip(a[k], a[j])]
    out = [r[n:] for r in a]
    for j, row in enumerate(rows):
        for k in range(n):
            z = Z
            for l, v in enumerate(row):
                z = plus(z, mul(v, out[l][k]))
            assert z == (ONE if j == k else Z)
    return out


def sparse_left_inverse(rows, cols):
    """Choose rows modulo one good prime, then construct the inverse over Q(i)."""
    parent = list(range(cols))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for r in rows.values():
        c = next(iter(r))
        for j in r:
            parent[root(j)] = root(c)
    blocks = defaultdict(list)
    for c in range(cols):
        blocks[root(c)].append(c)
    grouped = defaultdict(dict)
    for label, r in rows.items():
        grouped[root(next(iter(r)))][label] = r
    left = [{} for _ in range(cols)]
    shapes = Counter()
    for r, columns in sorted(blocks.items()):
        qs = grouped[r]
        pivots, labels = {}, []
        for key, values in sorted(qs.items()):
            x = {j: res(v) for j, v in values.items() if res(v)}
            while x:
                j = min(x)
                v = x[j]
                if j not in pivots:
                    s = pow(v, -1, PRIME)
                    pivots[j] = {k: u*s % PRIME for k, u in x.items()}
                    labels.append(key)
                    break
                for k, u in pivots[j].items():
                    y = (x.get(k, 0)-v*u) % PRIME
                    if y:
                        x[k] = y
                    else:
                        x.pop(k, None)
        assert set(pivots) == set(columns)
        iv = inverse([[qs[key].get(c, Z) for c in columns] for key in labels])
        for c, row in zip(columns, iv):
            left[c] = {k: v for k, v in zip(labels, row) if v != Z}
        shapes[len(columns), len(qs)] += 1
    return left, [[i, j, k] for (i, j), k in sorted(shapes.items())]


def sparse_column_entries(data):
    x = {}
    for a, b, q in data['symmetric_charge_normalized_entries']:
        assert 0 <= a <= b < 32 and (a, b) not in x and parse(q) != Z
        x[a, b] = parse(q)
    return x


def bilinear_form(basis):
    f = {}
    for (a, b), v in basis.items():
        add(f, (a, b), v)
        if a != b:
            add(f, (b, a), v)
    return f


def expand(f, prefix, r, suffix, scale=ONE):
    for w, z in r.items():
        add(f, prefix+w+suffix, mul(z, scale))


def free_commutator(u, v):
    f = {}
    for x, a in u.items():
        for y, b in v.items():
            z = mul(a, b)
            add(f, x+y, z)
            add(f, y+x, neg(z))
    return f


def apply_plan(plan, relations):
    out = {}
    for (pre, r, post), z in plan.items():
        expand(out, pre, relations[r], post, z)
    return out


def load_bracket(path):
    data = json.loads(path.read_bytes())
    assert data['corrected_table_chevalley_residual_entries'] == 0
    B = {}
    for v, a, b, *z in data['corrected_table_rows_w_a_b_real_num_den_imag_num_den']:
        assert (v, a, b) not in B
        B[v, a, b] = times(parse(z), F(1, 2))
    assert len(B) == 192 and all(0 <= v < 11 and 0 <= a < 32 and 0 <= b < 32 and z != Z
                                 and B[v, b, a] == z for (v, a, b), z in B.items())
    bypair = defaultdict(dict)
    for (v, a, b), z in B.items():
        bypair[a, b][v] = z
    return B, bypair


def cubic_certificate(B):
    rows = defaultdict(dict)
    for (w, a, b), z in B.items():
        for i in range(32):
            add(rows[tuple(sorted((i, a, b)))], 32*w+i, z)
    direct = {}
    triples = list(combinations_with_replacement(range(32), 3))
    for t in triples:
        q = {}
        for i in set(t):
            v = list(t)
            v.remove(i)
            a, b = v
            for w in range(11):
                z = times(B.get((w, a, b), Z), 1 if a == b else 2)
                add(q, 32*w+i, z)
        if q:
            direct[t] = q
    assert dict(rows) == direct
    left, shapes = sparse_left_inverse(rows, 352)
    assert len(triples) == 5984 and len(rows) == 2592
    assert shapes == [[1, 8, 160], [6, 41, 32]]
    return left, shapes, triples


def literal_form_certificate(path, bypair):
    native = json.loads(path.read_bytes())
    assert native['schema'] == '11d-actual-charge-normalized-symmetric-source-gauges-v1'
    cl = native['columns']
    forms = [sparse_column_entries(c) for c in cl]
    shapes = Counter(c['degree'] for c in cl)
    assert shapes == {1: 11, 2: 55, 5: 462}
    trace = []
    for c, m in zip(cl, forms):
        v = {}
        assert len(c['cartesian_axes']) == c['degree']
        for (a, b), z in m.items():
            for w, x in bypair[a, b].items():
                add(v, w, times(mul(z, x), 1 if a == b else 2))
        assert [v.get(w, Z) for w in range(11)] == list(map(parse, c['scalar_p_coefficients_in_B5_chart']))
        assert bool(v) == (c['degree'] == 1)
        trace.append(v)
    rows = defaultdict(dict)
    for i, col in enumerate(forms):
        for k, z in col.items():
            rows[k][i] = z
    left, blocks = sparse_left_inverse(rows, 528)
    form_columns = tuple(i for i, q in enumerate(cl) if q['degree'] != 1)
    vectors = [i for i, q in enumerate(cl) if q['degree'] == 1]
    iv = inverse([[trace[j].get(w, Z) for j in vectors] for w in range(11)])
    P = []
    for w in range(11):
        d = {}
        for j, k in enumerate(vectors):
            axpy(d, forms[k], iv[j][w])
        P.append(d)
    return forms, form_columns, left, P, blocks, cl


def relations(bypair, P, forms, form_ids, left):
    rel, deltas = {}, {}
    for a, b in combinations_with_replacement(range(32), 2):
        r = {(a, b): ONE if a == b else HALF}
        for w, z in bypair[a, b].items():
            axpy(r, P[w], neg(z))
        coeff = {}
        for k, l in enumerate(left):
            z = Z
            for at, v in l.items():
                z = plus(z, mul(v, r.get(at, Z)))
            add(coeff, k, z)
        assert set(coeff).issubset(form_ids)
        test = {}
        for k, z in coeff.items():
            axpy(test, forms[k], z)
        assert test == r
        rel[a, b] = bilinear_form(r)
        deltas[a, b] = coeff
    return rel, deltas


def commutator_certificates(left, P, rel):
    out = []
    for u, iv in enumerate(left):
        a, w = u % 32, u // 32
        rw = {}
        for t, v in iv.items():
            for i in set(t):
                pair = list(t)
                pair.remove(i)
                j, k = pair
                z = times(v, 1 if j == k else 2)
                # [D_a,P_w] = - C^{-1} [D(x), sum m_bc r_bc].
                add(rw, ((i,), (j, k), ()), neg(z))
                add(rw, ((), (j, k), (i,)), z)
        assert apply_plan(rw, rel) == free_commutator({(a,): ONE}, P[w])
        out.append(rw)
    return out


def central_redundancies(P, comm, rel, deltas, forms, bypair):
    """Express each literal p_v G1(u)-p_u G1(v) using only G2/G5."""
    @lru_cache(None)
    def normal(word):
        for n, (a, b) in enumerate(zip(word, word[1:])):
            if a >= b:
                pre, suf = word[:n], word[n+2:]
                if a == b:
                    return {(axis, pre+suf): z for axis, z in bypair[a, b].items()}
                d = {k: neg(v) for k, v in normal(pre+(b, a)+suf).items()}
                for axis, z in bypair[a, b].items():
                    add(d, (axis, pre+suf), times(z, 2))
                return d
        return {(-1, word): ONE}

    proofs = []
    for u, v in combinations(range(11), 2):
        plan = {}
        for (a, b), z in P[v].items():
            for (pre, r, post), t in comm[u*32+a].items():
                add(plan, (pre, r, post+(b,)), neg(mul(t, z)))
            for (pre, r, post), t in comm[u*32+b].items():
                add(plan, ((a,)+pre, r, post), neg(mul(t, z)))
        assert apply_plan(plan, rel) == free_commutator(P[u], P[v])
        coefficients = {}
        for (pre, r, post), x in plan.items():
            if not pre:
                assert len(post) == 2
                for j, z in deltas[r].items():
                    for (axis, w), t in normal(post).items():
                        add(coefficients, (j, axis, w), mul(x, mul(z, t)))
        out = {}
        for (j, axis, w), z in coefficients.items():
            for (a, b), t in bilinear_form(forms[j]).items():
                if axis != -1:
                    assert not w
                    add(out, (a, axis, (b,)), mul(z, t))
                else:
                    for (axis0, w0), x in normal((b,)+w).items():
                        add(out, (a, axis0, w0), mul(z, mul(t, x)))
        check = {}
        for axis, f, sign in ((v, P[u], ONE), (u, P[v], NEG)):
            for (a, b), t in f.items():
                add(check, (a, axis, (b,)), mul(t, sign))
        assert check and out == check
        proofs.append({'axes':[u, v], 'verified_nonzero_PBW_cells':len(out),
                       'literal_form_multipliers':[[j, axis, list(w), enc(z)]
                           for (j, axis, w), z in sorted(coefficients.items())]})
    return proofs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('translation', type=Path)
    parser.add_argument('literal_gauges', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    B, bp = load_bracket(args.translation)
    left, blocks, triples = cubic_certificate(B)
    forms, form_ids, finv, P, fblocks, native = literal_form_certificate(args.literal_gauges, bp)
    rel, deltas = relations(bp, P, forms, form_ids, finv)
    P = [bilinear_form(f) for f in P]
    comm = commutator_certificates(left, P, rel)
    pairs = central_redundancies(P, comm, rel, deltas, forms, bp)
    assert len(pairs) == 55 and len(form_ids) == 517
    data = {
        'schema':'11d-exact-scalar-source-origin-presentation-v1',
        'inputs_sha256':{str(p.name):sha256(p.read_bytes()).hexdigest()
                         for p in [args.translation,args.literal_gauges]},
        'commuting_cubic_rows':len(triples), 'cubic_linear_syzygy_matrix_rank_over_Qi':352,
        'cubic_connected_blocks_columns_rows_count':blocks,
        'cubic_exact_left_inverse':[[[list(t),enc(v)] for t,v in sorted(row.items())] for row in left],
        'literal_symmetric_gauge_rank_over_Qi':528,
        'literal_symmetric_connected_blocks_columns_rows_count':fblocks,
        'literal_tracezero_form_columns':len(form_ids),
        'literal_gauge_column_layout':[[q['degree'],q['cartesian_axes']] for q in native],
        'exact_free_word_commutator_identities':len(comm),
        'transverse_vector_PBW_redundancies':pairs,
        'augmentation_quotient':'k in weight 0',
        'scalar_source_quotient_Hilbert_series':'(1+t)^32/(1-t^2)^11 - 1',
        'scalar_source_quotient_central_minimal_Betti_higher':[[i,comb(11,i+1),2*(i+1)] for i in range(1,11)],
        'fixed_form_map_base_change_defect':'Tor_1^S(k,S/I) = I/mI',
        'examples_defect_dimensions':{'vertex':11,'null_quadric':1,'m_adic_jets_order_1_to_5':[comb(n+10,10) for n in range(1,6)]},
        'scope':'Global polynomial source gauge image and its base change. The full ordinary physical target gauge arrows are not supplied.',
    }
    args.output.write_text(json.dumps(data,separators=(',',':'),sort_keys=True)+'\n')
    print('exact cubic rank 352; literal symmetric gauge rank 528; 352 free-word and 55 PBW identities')


if __name__ == '__main__':
    main()
