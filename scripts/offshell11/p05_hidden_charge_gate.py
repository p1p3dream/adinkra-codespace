"""Exact necessary representation tests on the published P05 field/gauge content."""
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

# SU(3) torus weights in fundamental-weight coordinates, complexified.
one = [(0, 0)]
three = [(1, 0), (-1, 1), (0, -1)]
seven = one + three + [(-a, -b) for a, b in three]
space = 3 * one + seven  # spatial tangent after time gauge, not null polarizations


def power(v, k, sym=False):
    choose = combinations_with_replacement if sym else combinations
    return [(sum(a), sum(b)) for t in choose(v, k) for a, b in [zip(*t)]]


def tensor(v, w):
    return [(a+c, b+d) for (a,b), (c,d) in product(v,w)]


def irreps(v):
    # Weyl denominator product over the three positive roots.
    h = Counter(v)
    for x,y in [(2,-1), (-1,2), (1,1)]:
        old = h.copy()
        for (a,b), c in old.items():
            h[a-x,b-y] -= c
    out = {(a,b): c for (a,b), c in h.items() if a>=0 and b>=0 and c}
    assert all(c>0 for c in out.values())
    assert sum(c*(a+1)*(b+1)*(a+b+2)//2 for (a,b),c in out.items()) == len(v)
    return out


def main():
    assert irreps(three) == {(1,0):1}
    assert irreps(power(three,2,True)) == {(2,0):1}
    assert irreps(power(three,2)) == {(0,1):1}
    # Tables 1,3; y is a complex vector, t a real two-form, f a complex 3-form.
    channels = dict(metric=power(space,2,True), form=power(space,3),
                    auxiliary_B=5*one+15*seven+power(seven,2)+2*power(seven,3),
                    gravitino=tensor(space,4*(one+seven)), auxiliary_F=8*seven)
    assert [len(x) for x in channels.values()] == [55,120,201,320,56]
    B = sum([channels[k] for k in ('metric','form','auxiliary_B')], [])
    F = channels['gravitino']+channels['auxiliary_F']
    b,f = irreps(B),irreps(F)
    assert len(B)==len(F)==376 and b==f
    assert [irreps(v).get((2,0),0) for v in channels.values()] == [1,1,2,4,0]
    assert b[2,0]==b[0,2]==4
    # Independent obstruction using only the Z3 centre, before Weyl decomposition.
    triality = lambda w: [sum((a+2*b)%3 == k for a,b in w) for k in range(3)]
    assert triality(B)==triality(F)==[112,132,132]
    assert triality(B)[1]%8==4
    per_parity = lambda n: 2**((n+1)//2-1)  # add grading; complex Clifford dimension / 2
    assert per_parity(11)==32 and len(B)%32==24
    assert per_parity(8)==8 and len(B)%8==0 and b[2,0]%8==4
    print(json.dumps(dict(dimensions={k:len(v) for k,v in channels.items()},
        su3_multiplicities_each_parity={str(k):b[k] for k in sorted(b)},
        centre_eigenspace_dimensions_each_parity=triality(B),
        six_copies_by_channel={k:irreps(v).get((2,0),0) for k,v in channels.items()},
        g2_linear_orbit={'charges':11,'required_multiple_per_parity':32,'observed':376},
        fixed_axis_su3_quartet={'charges':8,'required_multiple_per_irrep_per_parity':8,
                               'observed_six':4}),indent=2))


if __name__ == '__main__':
    main()
