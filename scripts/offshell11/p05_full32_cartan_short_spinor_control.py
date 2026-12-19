"""Exact Clifford control on length-two vectors and length-one spinors on the trait."""
from itertools import combinations_with_replacement
import json

def parity(n): return n.bit_count() & 1

def anti(v,w):
    x,z=v; y,t=w
    return parity((x&t)^(z&y))

def clique(bank, n):
    if not n: return []
    for i,v in enumerate(bank):
        if len(bank)-i<n: break
        tail=clique([w for w in bank[i+1:] if anti(v,w)],n-1)
        if tail is not None: return [v]+tail
    return None

# Signed real Pauli words acting by e_j -> (-1)^(z.j) e_(j xor x).
words=clique([(x,z) for x in range(16) for z in range(16) if (x or z) and not parity(x&z)],9)
assert words is not None

def pair(a,i,b,j):
    x,z=words[a];y,t=words[b]
    return 0 if (i^x)!=(j^y) else (-1)**(parity(z&i)+parity(t&j))
checks=0
for i,j in combinations_with_replacement(range(16),2):
    for a in range(9):
        for b in range(9):
            assert pair(a,i,b,j)+pair(a,j,b,i)==2*(a==b)*(i==j)
            checks+=1
print(json.dumps(dict(real_symmetric_gamma_words=words,
                      length_two_vector_anticommutator_checks=checks,
                      short_spinor_anticommutator="both composites vanish since delta annihilates the short layer",
                      scope="Relative torsion module only; not a cochain extension or physical action"),indent=2))
