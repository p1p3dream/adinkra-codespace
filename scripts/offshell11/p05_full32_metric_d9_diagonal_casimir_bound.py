"""Bound the full diagonal B5 Casimir spectrum, not the multiplicities."""
from itertools import combinations_with_replacement, product
from math import prod

p = 65521
spin = list(product((-1, 1), repeat=5))
bounds = []
for j in range(1, 6):
    top8 = sum(sorted((sum(w[:j]) for w in spin), reverse=True)[:8])
    assert top8 % 2 == 0
    bounds.append(top8 // 2 + 2*j + 2*min(j, 2))
weights = [x[::-1] for x in combinations_with_replacement(range(bounds[0]+1), 5)
           if all(sum(x[::-1][:j+1]) <= b for j,b in enumerate(bounds))]
rho2 = (9, 7, 5, 3, 1)
values = {sum(u*(u+r) for u,r in zip(x,rho2)) for x in weights}
nonzero = sorted(values - {0})
assert (bounds, len(weights), len(nonzero), max(values)) == ([8,16,18,22,25],835,131,290)
assert all(0 < a < p for a in nonzero)
def projector(c):
    return prod((1-c*pow(a,-1,p)) % p for a in nonzero) % p
assert projector(0) == 1 and all(projector(a)==0 for a in nonzero)
print("prefix bounds:", bounds, "candidate weights:",len(weights),
      "nonzero eigenvalue candidates:",len(nonzero),"max:",max(values))
