"""Solve the natural 101-row raw matrix using previously archived entries only."""
import hashlib
import json
from pathlib import Path

D = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P05"
def load(s):
    b = next(D.glob("p05_full32_metric_d9_" + s + ".json")).read_bytes()
    return json.loads(b), hashlib.sha256(b).hexdigest()
base,h0 = load("materialized_100_weyl_roster-20261203")
cross,h1 = load("genuine_panel100_103_bootstrap-20261203")
read,h2 = load("materialized_104_two_functionals-20261204")
assert cross["carry"] == read["prior"] == h0 and read["cross"] == h1
c = base["literal_natural100_carry"]
p = 65521
def dot(a,b):
    return sum(u*v for u,v in zip(a,b,strict=True)) % p
U = c["top_matrix"]
Tcols = list(zip(*c["tau"]))
A = [row + [dot(row,t) for t in Tcols] for row in U]
ids = [tuple(k) for k in c["top_ids"] + c["kernel_ids"]]
old = {tuple(k):v for k,v in c["raw_cache"]}
new = {tuple(k):v for k,v in cross["new_cache"]}
A += [[old[k][i] for k in ids] for i in range(58)]
A += [[new[k][i] for k in ids] for i in range(4)]
g = next(g for g in read["groups"] if g["highest"] == "42200")
assert g["ids"] == [["weyl","42200",0,1]]
z = {r["row"]:r["values"][0] for r in g["entries"] if r["ids"] == g["ids"]}
assert len(z) == len(g["entries"]) == 104
A = [r + [z[i]] for i,r in enumerate(A)]
y = c["verified_product"] + cross["target"]
assert len(A)==len(y)==104 and all(len(r)==101 for r in A)
M = [row[:] + [b] for row,b in zip(A[:101], y[:101],strict=True)]
det = 1
for j in range(101):
    k = next(k for k in range(j,101) if M[k][j]%p)
    if k != j:
        M[j],M[k] = M[k],M[j]
        det = -det
    v = M[j][j]%p
    det = det*v%p
    M[j] = [u*pow(v,-1,p)%p for u in M[j]]
    for i in range(101):
        if i!=j:
            h=M[i][j]
            M[i]=[(u-h*v)%p for u,v in zip(M[i],M[j])]
x = [r[-1] for r in M]
res = [(v-dot(r,x))%p for r,v in zip(A,y)]
assert det == 4160 and x[-1] == 19023 and not any(res[:101])
print(json.dumps(dict(prime=p,input_digests=[h0,h1,h2],column_ids=ids+g["ids"],
                      raw_coefficients=x,determinant_101=det,
                      residual_0_103=res),indent=2))
