"""Normalize a boundary-annihilating linear functional on the count-two spinor cycles."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

src = Path(__file__).resolve().parents[2] / 'docs/11d-offshell-work/P05/p05_full32_cartan_count2_spinor_cohomology-20261203.json'
data = src.read_bytes()
receipt = json.loads(data)
w = receipt['cycle_augmented_minor']
assert len(w['columns']) == 12 and w['columns'][-1] == 13
assert receipt['degree_one_rank'] == 11 and receipt['H2_spinor_multiplicity'] == 1
m = [list(map(F, row)) for row in w['matrix']]
n = len(m)
# M^T L = e_last; Q-linear Gaussian elimination.
a = [list(row) + [F(i == n-1)] for i,row in enumerate(zip(*m))]
for i in range(n):
    j = next(j for j in range(i,n) if a[j][i])
    a[i],a[j] = a[j],a[i]
    f = a[i][i]
    a[i] = [v/f for v in a[i]]
    for j in range(n):
        if j != i:
            f = a[j][i]
            a[j] = [v-f*t for v,t in zip(a[j],a[i])]
L = [row[-1] for row in a]
assert [sum(x*y for x,y in zip(L,col)) for col in zip(*m)] == [0]*(n-1)+[1]
print(json.dumps(dict(source_sha256=sha256(data).hexdigest(), point=receipt['cartan_point'],
                      support=[dict(coordinate=r, coefficient=str(c)) for r,c in zip(w['rows'],L) if c],
                      value_on_reference_nonboundary=1, physical_class_evaluated=False),indent=2))
