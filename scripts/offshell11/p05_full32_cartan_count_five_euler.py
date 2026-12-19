"""Character-only obstruction on the equation sector of the Cartan ideal."""
from contextlib import redirect_stdout
from functools import cache
from io import StringIO
import json

# The original count-three checker prints its own receipt on import.
with redirect_stdout(StringIO()):
    import p05_full32_cartan_compact_panel as panel


@cache
def spectator(k):
    return panel.tensor(panel.spin, panel.power(panel.U, k, exterior=True))


def multiplicity(j, r):
    # A B5 Weyl element reverses the boost and leaves the B4 character fixed.
    q = min(r, j-r)
    return sum((-1)**i * panel.mult(
        panel.tensor(spectator(5-r), panel.symV(q-i)),
        tuple(j + 2*(k < i) for k in range(4))
    ) for i in range(q+1))


rows = [[multiplicity(j, r) for r in range(min(5,j)+1)] for j in range(6)]
dims = list(map(sum, rows))
assert all(n >= 0 for row in rows for n in row)
assert dims == [1, 8, 22, 22, 6, 0]
chi = sum((-1)**j * n for j,n in enumerate(dims[:5]))
assert chi == -1
print(json.dumps(dict(radical_count=5, by_radical_lambda_degree=rows,
                      ghost_0_through_5=dims, euler_0_through_4=chi), indent=2))
