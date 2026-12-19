"""Four residue-field tests for new chart columns modulo the sealed 96-column frontier."""
from pathlib import Path
import json
from hashlib import sha256

D=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
hashes={}
def read(stem):
    path=D/(stem+"-20261203.json")
    raw=path.read_bytes()
    hashes[path.name]=sha256(raw).hexdigest()
    return json.loads(raw)
stem="p05_full32_metric_b8_"
base=read(stem+"traceless_block")
shape=read(stem+"traceless_shapovalov")
sl=read(stem+"traceless_slices")
ra=read(stem+"traceless_raising")
sc=read(stem+"scalar_block")["modular_top"]
tr=[v for b in base["blocks"] for v in b["columns"]]
tr.extend(z["column"] for z in shape["new_columns"])
tr.extend(z["column"] for b in sl["blocks"] for z in b["new_columns"])
tr.extend(z["column"] for b in ra["blocks"] for z in b["columns"])
assert len(tr)==96
cols=tr+[v for b in sc["scalar_top_blocks"] for v in b["columns"]]+list(zip(*base["trace_subtracted_family"]))
p=65521
a=[list(v) for v in cols]
pivs=[]
for k in range(42):
    i=len(pivs)
    j=next((j for j in range(i,len(a)) if a[j][k]),None)
    if j is None:continue
    a[i],a[j]=a[j],a[i]
    t=pow(a[i][k],-1,p)
    a[i]=[(t*y)%p for y in a[i]]
    for j in range(len(a)):
        if i!=j and a[j][k]:
            t=a[j][k]
            a[j]=[(x-t*y)%p for x,y in zip(a[j],a[i])]
    pivs.append(k)
free=[k for k in range(42) if k not in pivs]
assert len(free)==4
L=[]
for k in free:
    u=[int(j==k) for j in range(42)]
    for i,t in enumerate(pivs):u[t]=-a[i][k]%p
    L.append(u)
def readout(v):return [sum(x*y for x,y in zip(row,v))%p for row in L]
assert not any(any(readout(v)) for v in cols)
r=readout(sc["corrected_r"])
assert any(r)
print(json.dumps({"bound_inputs":hashes,"prime":p,"traceless_columns":96,"rank":len(pivs),
    "free_chart_rows":free,"annihilating_rows":L,"corrected_r_in_quotient":r,
    "scope":"Exact over the residue field only. Four independent new quotient columns imply a unit full-chart minor if they are reductions of genuine global columns."},indent=2))
