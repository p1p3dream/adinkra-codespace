#!/usr/bin/env python3
"""Exact rank test for the count-two Cartan spinor obstruction space."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
import p05_full32_cartan_count5_cohomology as base
cl,ct=base.cl,base.ct
DIM = {1:(9,4),2:(12,10,1),3:(6,6,1)}
ROOT = Path(__file__).resolve().parents[2]
CHARACTER = ROOT / "docs/11d-offshell-work/P05/p05_full32_cartan_radical_target-20261203.json"
def panel(j,r,w,groups):
    a=j-r
    cols=groups[0 if a and r else (1 if a else 2)]
    weight=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
    n=14+r
    words=cl.radical_masks(n)
    basis=[(u,m,e) for u in range(256) if u.bit_count()%2==(j+1-n)%2
           for e in range(16)
           for m in words.get(tuple(x+y-z for x,y,z in zip(weight,w[u],cl.gram.W[e][1:])),())]
    rows=defaultdict(lambda:defaultdict(int))
    for s,(rad,spin,aa,rr) in enumerate(cols):
        scale=2*(a*aa+r*rr)
        for k,(u,m,e) in enumerate(basis):
            for v,c in spin[u].items(): rows[s,v,m,e][k]+=int(c)
            for q,c in base.exterior(m,rad).items(): rows[s,u,q,e][k]+=2*c
            for t,c in rad[e].items(): rows[s,u,m,t][k]+=2*c
            if scale: rows[s,u,m,e][k]+=scale
    rows={k:base.clean(v) for k,v in rows.items() if base.clean(v)}
    free,mod=base.modular_kernel(len(basis),rows)
    assert len(free) == DIM[j][r]
    val=[{i:base.small_lift(c) for i,c in z.items()} for z in mod]
    assert all(not sum(c*v.get(i,0) for i,c in y.items()) for v in val for y in rows.values())
    assert [[v.get(i,0) for i in free] for v in val]==[
        [int(i==k) for i in range(len(free))] for k in range(len(free))]
    return [{(r,*basis[i]):c for i,c in v.items()} for v in val], {
        "ghost":j,"radical_lambda_degree":r,"weight_space_dimension":len(basis),
        "stabilizer_rows":len(rows),"exact_nullity":len(free)
    }
def diff(x):
    grouped=defaultdict(dict)
    for (r,u,m,e),c in x.items():grouped[e][r,u,m]=c
    return {(*k,e):c for e,x in grouped.items() for k,c in ct.diff(x,ct.POINT).items()}
def main():
    data = json.loads(CHARACTER.read_text())
    assert data["totals"] == [2,13,23,13,2,0]
    assert all(tuple(data["bidegrees"][j]) == v for j,v in DIM.items())
    gs = base.compact_lie()
    tangent = [base.stabilizer(gs,p) for p in (ct.POINT,ct.POINT[1:],ct.POINT[:1])]
    assert [n for n,k in tangent] == [16,11,11]
    groups = [base.stabilizer_actions(gs,k) for n,k in tangent]
    _,w,*_ = cl.pc.active_data()
    columns, profiles = {}, []
    for j in (1,2):
        columns[j] = []
        for r in range(j+1):
            values, info = panel(j,r,w,groups)
            columns[j].extend(values)
            profiles.append(info)
    images = {j:[diff(x) for x in c] for j,c in columns.items()}
    assert all(not diff(y) for a in images.values() for y in a)
    rows = {j:base.matrix(y) for j,y in images.items()}
    r1 = base.rank(rows[1],13)
    r2,ker = cl.exact_kernel(rows[2],23)
    assert (r1,r2,len(ker)) == (11,11,12)
    for coefs in ker:
        cycle = defaultdict(F)
        for c,x in zip(coefs,columns[2]):
            if c:
                for k,v in x.items():
                    cycle[k] += c*v
        cycle = base.clean(cycle)
        joined = base.matrix([*images[1],cycle])
        if base.rank(joined,14)==12:
            break
    else:
        raise AssertionError("missing nonboundary")
    assert cycle and not diff(cycle)
    print(json.dumps({
        "schema":"p05-full32-cartan-count-two-spinor-cohomology-v1",
        "cartan_point":ct.POINT, "orbit_tangent_ranks":[n for n,k in tangent],
        "sector_totals":data["totals"],"spectator_compact_type":"Spin(9) spinor 16",
        "stabilizer_profiles":profiles, "d_squared_checked_columns":36,
        "degree_one_rank":r1, "degree_two_rank":r2,
        "degree_one_minor":base.rank_minor(rows[1],13,r1),
        "degree_two_minor":base.rank_minor(rows[2],23,r2),
        "cycle_in_ghost_two_evaluation_basis":coefs,
        "cycle_augmented_minor":base.rank_minor(joined,14,12),
        "cycle_support":len(cycle), "H2_spinor_multiplicity":1,
        "physical_radical_action_tested":False
    },indent=2))


if __name__ == "__main__":
    main()
