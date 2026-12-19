"""Character audit in doubled weight coordinates; no matrices on theta space."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

def add(*vs):
    return tuple(map(sum, zip(*vs)))

s = list(product((-1, 1), repeat=5))
v = [(0,)*5] + [tuple(2*b*(i == j) for j in range(5)) for i in range(5) for b in (-1,1)]
sv = Counter(add(a,b) for a in s for b in v)
cubic = Counter(add(a,b,c) for a,b,c in combinations_with_replacement(s,3))
A = cubic.copy()
A.subtract(sv)
I = Counter(add(a,b,c) for a in s for b,c in combinations(v,2))
I.subtract(sv)
assert min(A.values()) >= 0 and min(I.values()) >= 0
def highest(ch, typ):
    rho = (9,7,5,3,1) if typ == 'B' else (8,6,4,2,0)
    shifts = []
    for perm in permutations(range(5)):
        sign = (-1)**sum(perm[i]>perm[j] for i,j in combinations(range(5),2))
        for ds in product((-1,1),repeat=5):
            sgn = (-1)**ds.count(-1)
            if typ=='D' and sgn<0:
                continue
            shifts.append((tuple(rho[i]-ds[i]*rho[perm[i]] for i in range(5)),sign*sgn))
    out={}
    for w,m in ch.items():
        if m==0 or not (w[0]>=w[1]>=w[2]>=w[3]>=(w[4] if typ=='B' else abs(w[4]))) or (typ=='B' and w[4]<0):
            continue
        n=sum(sgn*ch.get(add(w,x),0) for x,sgn in shifts)
        if n:out[w]=n
    return out
tw=(3,3,1,1,1)
assert highest(A,'B') == {(3,3,3,3,3):1,tw:1}
assert highest(I,'B') == {tw:1}
assert highest(I,'D') == {(3,a,1,1,b):1 for a in (1,3) for b in (-1,1)}
assert (sum(A.values()),sum(I.values()))==(5632,1408)
k=(45-10)*32
assert (k,1408-k,k-55,1408-k-55)==(1120,288,1065,233)
print('B5 and D5 characters verified; contraction kernel 1120, image 288; post-gauge lower bounds 1065L and 233L.')
