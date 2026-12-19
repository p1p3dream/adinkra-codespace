"""Count the compact spinor channel hit by a radical charge on the physical lift."""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
import json

with redirect_stdout(StringIO()):
    import p05_full32_cartan_compact_panel as p

rows = []
for j in range(6):
    row = []
    for r in range(min(j, 2)+1):
        q = min(r, j-r)
        # Multiplicity of U equals singlets after tensoring by self-dual U.
        spectator = p.tensor(p.tensor(p.spin, p.power(p.U, 2-r, True)), Counter(p.U))
        row.append(sum((-1)**i*p.mult(p.tensor(spectator, p.symV(q-i)),
                   tuple(j+2*(k<i) for k in range(4))) for i in range(q+1)))
    rows.append(row)
dims = list(map(sum, rows))
assert dims == [2, 13, 23, 13, 2, 0]
print(json.dumps(dict(radical_count=2, compact_type="Spin(9) spinor 16",
                      bidegrees=rows, totals=dims, euler_through_degree_four=1), indent=2))
