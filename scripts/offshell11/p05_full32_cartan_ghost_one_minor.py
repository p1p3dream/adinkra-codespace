#!/usr/bin/env python3
"""Certify the rank-four Cartan degree-one differential without fitting cochains."""
import json
import p05_full32_cartan_boundary_minor as ct
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
cl = ct.cl
maps = cl.pc.label_maps()[:8]
spin = [[cl.pc.spinlift(m,u) for u in range(256)] for m in maps]
ROWS = (
    (0, 134, (0, 1, 2, 3, 4, 8, 9, 10, 11, 12, 13, 14, 15)),
    (0, 152, (0, 1, 2, 4, 7, 8, 9, 10, 11, 12, 13, 14, 15)),
    (1, 130, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14, 15)),
    (1, 136, (0, 1, 2, 3, 4, 7, 8, 9, 10, 11, 12, 13, 14, 15)),
)
COLS = (0, 1, 2, 3)


@lru_cache(None)
def actword(s,m):
 acc=defaultdict(int)
 for k,i in enumerate(m):
  for j,c in maps[s][i].items():
   if i!=j and j in m:continue
   z=m[:k]+(j,)+m[k+1:]
   acc[tuple(sorted(z))]+=cl.pc.sign(z)*c
 return tuple((m,c) for m,c in acc.items() if c)
def act(s,v):
 acc=defaultdict(F)
 for (u,m),c in v.items():
  for j,d in spin[s][u].items():acc[j,m]+=c*d
  for q,d in actword(s,m):acc[u,q]+=c*d
 return {k:v for k,v in acc.items() if v}
def build(r):
 _,w,*_=cl.pc.active_data()
 h=cl.sum_weight([0])
 N=13+r
 exp=cl.radical_masks(N)
 basis=[(u,m) for u in range(256) if u.bit_count()%2==(1-N)%2
        for m in exp.get(tuple(a+b for a,b in zip(h,w[u])),())]
 rows=defaultdict(dict)
 for k,p in enumerate(basis):
  for s in range(4):
   for (u,m),coeff in act(s,{p:1}).items():rows[s,u,m][k]=coeff
 rank,ker=cl.exact_kernel(rows,len(basis))
 assert (len(basis),rank,len(ker)) == ((768,765,3),(212,210,2))[r]
 out=[]
 for k in ker:
  values={0:{p:F(x) for p,x in zip(basis,k) if x}}
  while len(values)<16:
   old=len(values)
   for i,v in list(values.items()):
    for s in range(4,8):
     for j,c in maps[s][i].items():
      if j not in values:
       values[j]={n:y/c for n,y in act(s,v).items()}
   assert len(values)>old
  for i,v in values.items():
   for s in range(8):
    expect={p:y*c for j,c in maps[s][i].items() for p,y in values[j].items()}
    assert act(s,v)==expect,(r,i,s,len(act(s,v)),len(expect))
  out.append(values)
 return out, (len(basis),rank,len(ker))


def evaluation(r,vs,point):
 out=defaultdict(F)
 for i,a in point:
  if (i<16)==bool(r):
   for (u,m),c in vs[i%16].items():out[r,u,m]+=a*c
 return {k:v for k,v in out.items() if v}
def main():
    built = [build(r) for r in range(2)]
    inputs = [evaluation(r,v,ct.POINT) for r,(bank,counts) in enumerate(built) for v in bank]
    images = [ct.diff(v,ct.POINT) for v in inputs]
    assert all(not ct.diff(v,ct.POINT) for v in images)
    minor = [[images[i].get(k,F(0)) for i in COLS] for k in ROWS]
    det = ct.determinant(minor)
    assert det == -6144
    print(json.dumps({
        "schema":"p05-full32-cartan-ghost-one-minor-v1",
        "cartan_point":ct.POINT,
        "highest_weight_space_rank_nullity":[counts for bank,counts in built],
        "simple_generator_identities":len(inputs)*16*8,
        "d_squared_zero_columns":len(inputs),
        "selected_rows":ROWS, "zero_based_columns":COLS,
        "selected_minor":[[str(x) for x in row] for row in minor],
        "determinant":str(det),
        "scope":"Rank at least four for d1; the separate rank-six d2 and the ten-dimensional compact ghost-two cochain space force equality."
    },indent=2))


if __name__ == "__main__":
    main()
