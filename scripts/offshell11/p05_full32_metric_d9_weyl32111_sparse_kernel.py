"""Build the modular right kernel of the archived Weyl 32111 highest constraints."""
import gzip
import hashlib
import heapq
import json
from pathlib import Path

P = 65521
CAP = 15_000_000
base = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P05"
source = base / "p05_full32_metric_d9_genuine_final_constraint_family_static_H-20261204.json.gz"
digest = hashlib.sha256(source.read_bytes()).hexdigest()
assert digest == "a614350bee63382c2123ad8473c933f63cf4c3b3c84bf32c36ddcffe69654ecc"
data = json.loads(gzip.decompress(source.read_bytes()))
n = len(data["keys"])
rows = list(map(dict, data["H"]))
incident = [set() for _ in range(n)]
for i, row in enumerate(rows):
    for j in row:
        incident[j].add(i)
heap = [(len(row), i) for i, row in enumerate(rows) if row]
heapq.heapify(heap)
pivots = []
work = 0
while heap:
    size, i = heapq.heappop(heap)
    row = rows[i]
    if size != len(row):
        continue
    j = min(row, key=lambda k: (len(incident[k]), k))
    inv = pow(row[j], -1, P)
    eq = {k: (v * inv) % P for k, v in row.items()}
    work += len(eq)
    pivots.append((j, eq, i))
    for k in row:
        incident[k].remove(i)
    rows[i] = {}
    for t in sorted(incident[j]):
        other = rows[t]
        a = other[j]
        for k, v in eq.items():
            nv = (other.get(k, 0) - a*v) % P
            if nv:
                other[k] = nv
                incident[k].add(t)
            else:
                del other[k]
                incident[k].remove(t)
        work += len(eq)
        if other:
            heapq.heappush(heap, (len(other), t))
    assert work <= CAP
free = sorted(set(range(n)) - {j for j, _, _ in pivots})
basis = []
elim_work = work
for f in free:
    x = {f: 1}
    for j, eq, _ in reversed(pivots):
        v = -sum(c*x.get(k, 0) for k, c in eq.items()) % P
        work += len(eq)
        if v:
            x[j] = v
    assert all(sum(c*x.get(k, 0) for k, c in row) % P == 0 for row in data["H"])
    work += sum(map(len, data["H"]))
    assert work <= CAP
    basis.append(sorted(x.items()))
assert (len(pivots), len(free)) == (7734, 24)
out = {"prime": P, "source_sha256": digest, "rank": len(pivots), "free": free,
       "kernel": basis, "pivot_columns": [j for j, _, _ in pivots],
       "pivot_input_rows": [i for _, _, i in pivots], "elimination_slot_visits": elim_work,
       "total_arithmetic_slot_visits_including_verification": work}
dest = base / "p05_full32_metric_d9_weyl32111_sparse_kernel-20261204.json"
dest.write_text(json.dumps(out, separators=(",", ":"))+"\n")
print(dest.name, len(pivots), len(free), elim_work, work, hashlib.sha256(dest.read_bytes()).hexdigest())
