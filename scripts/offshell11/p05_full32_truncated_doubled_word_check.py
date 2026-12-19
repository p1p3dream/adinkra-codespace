"""Exact finite internal checks for the truncated doubled word proof, at t=1."""
from collections import Counter
from itertools import combinations
import json


def sign(n):
    return (-1) ** (n.bit_count() % 2)


def exterior(i, e):
    return sign(e & ((1 << i) - 1))


def gamma(i, g):
    return g ^ (1 << i), sign(g & ((1 << i) - 1))


def clean(c):
    return Counter({k: v for k, v in c.items() if v})


# A term is (delta power, original slot, Clifford word, exterior word).
def charge(i, vec):
    out = Counter()
    for (p, s, g, e), c in vec.items():
        h, a = gamma(i, g)
        out[p + s, 1-s, h, e] += a*c
        if e & (1 << i):
            out[p, s, g, e ^ (1 << i)] += sign(g)*exterior(i, e)*c
    return clean(out)


def normalize_output(vec):
    # Apply M inverse = gamma_5 ... gamma_0 after extracting delta^2.
    assert all(p >= 2 for p, s, g, e in vec)
    out = Counter()
    for (p, s, g, e), c in vec.items():
        if p != 2:
            continue
        for i in range(6):
            g, a = gamma(i, g)
            c *= a
        out[s, g, e] += c
    return clean(out)


def relation(out):
    res = Counter()
    for (s, g, e), c in out.items():
        if s == 0:
            res[g, e] -= 2*c
        else:
            for i in range(6):
                if e & (1 << i):
                    h, a = gamma(i, g)
                    res[h, e ^ (1 << i)] += c*sign(g)*a*exterior(i, e)
    return clean(res)


def main():
    E = [sum(1 << i for i in a) for k in range(3) for a in combinations(range(16), k)]
    checks = 0
    for e in E:
        for s in range(2):
            for g in (0, 1, 0x5a5a):
                v = Counter({(0, s, g, e): 1})
                for i in reversed(range(6)):
                    v = charge(i, v)
                assert not relation(normalize_output(v))
                checks += 1
    # Wedge divisibility after the common shear, in fifteen remaining labels.
    sets = {}
    for top in (1, 2):
        masks = {sum(1 << i for i in a) for k in range(top+1)
                 for a in combinations(range(15), k)}
        counts = []
        for i in range(3):
            masks = {m for m in masks if m & (1 << i)}
            counts.append(len(masks))
        assert not masks
        sets[str(top)] = counts
    print(json.dumps({"normalized_six_word_column_checks_at_t_one": checks,
                      "exterior_basis_size": len(E),
                      "intersection_dimensions_after_each_wedge_label": sets},
                     indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
