"""First two syzygy symbol ranks in the reduced 16-label Clifford order."""
from fractions import Fraction
from itertools import combinations
import json


def signed_word(word):
    inv = sum(a > b for n, a in enumerate(word) for b in word[n+1:])
    bits = 0
    for i in word:
        bits ^= 1 << i
    return ((len(word)-bits.bit_count())//2, bits), (-1)**inv


def add(v, k, n):
    v[k] = v.get(k, 0) + n
    if not v[k]:
        del v[k]


def rank(cols):
    piv = {}
    for v in cols:
        v = v.copy()
        while v:
            k = min(v)
            if k not in piv:
                s = Fraction(1, v[k])
                piv[k] = {a: c*s for a,c in v.items()}
                break
            s = v[k]
            for a,c in piv[k].items():
                add(v, a, -s*c)
    return len(piv)


def check():
    I = range(16)
    rel = [[(i,j,1),(j,i,1)] for i,j in combinations(I,2)]
    rel += [[(i,i,1),(0,0,-1)] for i in range(1,16)]
    ranks = {}
    for degree in (2,3):
        cols = []
        for prefix in ([()] if degree==2 else [(i,) for i in I]):
            for r in rel:
                col, out = {}, {}
                for i,j,n in r:
                    a,s = signed_word(prefix+(i,))
                    add(col,(a,j),s*n)
                    b,h = signed_word(prefix+(i,j))
                    add(out,b,h*n)
                assert not out
                cols.append(col)
        ranks[str(degree)] = rank(cols)
    assert ranks == {'2':135, '3':1360}
    assert 121*16-576 == ranks['3']
    return dict(relations=len(rel), d2_ranks_by_total_degree=ranks,
                degree3_kernel=16*135-ranks['3'],
                generic_DVR_ranks_first_three=[65536,15*65536,120*65536])


if __name__ == '__main__':
    print(json.dumps(check(), indent=2, sort_keys=True))
