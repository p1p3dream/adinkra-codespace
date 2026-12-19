"""Counts for the finite vector-valued changed-gauge lift on one null-normal trait."""
from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from io import StringIO
import json
with redirect_stdout(StringIO()):
    import p05_full32_cartan_compact_panel as p

@cache
def spectator(n,h):
    # Exterior duality uses the trivial determinant of the compact 16-spinor.
    z=p.tensor(p.tensor(p.spin,p.power(p.U,min(n,16-n),True)),Counter(p.V))
    return p.tensor(z,p.symV(h))

def count(N,j):
    result=0
    for r in range(j+1):
        if not 0 <= N-r <= 16: continue
        q=min(r,j-r)
        result+=sum((-1)**i*p.mult(spectator(N-r,q-i),tuple(j+2*(k<i) for k in range(4))) for i in range(q+1))
    return result

rows={N:[count(N,j) for j in (1,2,3)] for N in range(2,21,2)}
assert rows[2]==[9,15,6] and rows[4]==[21,53,46] and rows[20]==[0,0,0]
assert sum(row[1] for row in rows.values())==627
assert sum(row[2] for row in rows.values())==882
print(json.dumps({'ghost_columns':[1,2,3],'dimensions_by_count':rows,
                  'fixed_initial_coordinates':15,'higher_unknowns':612,'higher_rows':876},indent=2))
