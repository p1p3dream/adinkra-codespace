#!/usr/bin/env python3
"""Exact Lorentz three-form injection into theta16 via the first 00100 copy."""

import hashlib
import json
import struct
from math import lcm
from pathlib import Path
from fractions import Fraction
from collections import defaultdict,deque
from itertools import combinations
V=[1,2,3,4,5,0,-5,-4,-3,-2,-1]
triples=list(combinations(range(11),3)); ix={t:i for i,t in enumerate(triples)}
spinw=lambda i:tuple(1 if not (i>>(4-a))&1 else -1 for a in range(5))
def vstep(i,r,dir):
 k=r+1; v=V[i]; out=None
 if r<4:
  if dir==1:
   if v==k+1:out=(k,1)
   if v==-k:out=(-(k+1),-1)
  else:
   if v==k:out=(k+1,1)
   if v==-(k+1):out=(-k,-1)
 else:
  if dir==1:
   if v==0:out=(5,2)
   if v==-5:out=(0,-1)
  else:
   if v==5:out=(0,1)
   if v==0:out=(-5,-2)
 return None if out is None else (V.index(out[0]),out[1])
def step_field(p,r,dir):
 o=defaultdict(Fraction)
 for col,c in p.items():
  t=triples[col]
  for j in range(3):
   z=vstep(t[j],r,dir)
   if z is None:continue
   n,k=z
   q=list(t);q[j]=n
   if len(set(q))<3:continue
   inv=sum(q[a]>q[b] for a in range(3) for b in range(a+1,3))
   o[ix[tuple(sorted(q))]]+=c*k*(-1 if inv&1 else 1)
 return {k:v for k,v in o.items() if v}
sp_lookup={spinw(i):i for i in range(32)}
spin_steps={}
for rr in range(5):
 for dd in (-1,1):
  rw=[0]*5;rw[rr]+=2*dd
  if rr<4:rw[rr+1]-=2*dd
  spin_steps[rr,dd]=[
   sp_lookup.get(tuple(spinw(frm)[a]+rw[a] for a in range(5)))
   for frm in range(32)
  ]
def step_spin(p,r,dir):
 o=defaultdict(Fraction)
 steps=spin_steps[r,dir]
 for mask,c in p.items():
  active=mask
  while active:
   frm=(active&-active).bit_length()-1
   active&=active-1
   to=steps[frm]
   if to is None or mask>>to&1:continue
   low,high=sorted((frm,to));between=mask&(((1<<high)-1)^((1<<(low+1))-1))
   o[mask^(1<<frm)^(1<<to)]+=c*(-1 if between.bit_count()&1 else 1)
 return {k:v for k,v in o.items() if v}
def scale(p,a):return {k:v*a for k,v in p.items() if v*a}
def sub(p,q,a=1):
 z=defaultdict(Fraction,p)
 for k,v in q.items():z[k]-=a*v
 return {k:v for k,v in z.items() if v}
hi=ix[(0,1,2)]; seed={(1<<0)|(1<<3):Fraction(1),(1<<1)|(1<<2):Fraction(-1)}
assert all(not step_field({hi:Fraction(1)},r,1) and not step_spin(seed,r,1) for r in range(5))
B={hi:({hi:Fraction(1)},seed)}; queue=deque([hi])
while queue:
 p=queue.popleft();f,s=B[p]
 for r in range(5):
  g=step_field(f,r,-1);h=step_spin(s,r,-1)
  while g:
   k=min(g)
   if k not in B:break
   a=g[k];g=sub(g,B[k][0],a);h=sub(h,B[k][1],a)
  if not g:
   assert not h
   continue
  k=min(g);a=g[k];g=scale(g,1/a);h=scale(h,1/a)
  B[k]=(g,h);queue.append(k)
assert len(B)==165
for p,(f,s) in B.items():
 for r in range(5):
  g=step_field(f,r,1);h=step_spin(s,r,1)
  while g:
   k=min(g);a=g[k];g=sub(g,B[k][0],a);h=sub(h,B[k][1],a)
  assert not h

# Convert the lowering-generated triangular field basis to all 165
# independent coordinate three-forms.
J2={}
for p in reversed(range(165)):
 f,s=B[p]
 assert f[p]==1 and all(q>=p for q in f)
 z=s
 for q,a in f.items():
  if q!=p:z=sub(z,J2[q],a)
 J2[p]=z
assert J2[hi]==seed
for p in range(165):
 for r in range(5):
  for direction in (-1,1):
   expect={}
   for q,a in step_field({p:Fraction(1)},r,direction).items():
    expect=sub(expect,J2[q],-a)
   assert step_spin(J2[p],r,direction)==expect

def wedge_sign(a,b):
 assert not a&b
 inv=sum((b&((1<<i)-1)).bit_count() for i in range(32) if a>>i&1)
 return -1 if inv&1 else 1

L={(1<<a)|(1<<(31-a)):Fraction(-1 if (a&21).bit_count()&1 else 1) for a in range(16)}
assert all(not step_spin(L,r,1) and not step_spin(L,r,-1) for r in range(5))
L7={}
for subset in combinations(range(16),7):
 mask,coeff=0,1
 for a in subset:
  pair=(1<<a)|(1<<(31-a))
  coeff*=L[pair]*wedge_sign(mask,pair)
  mask|=pair
 L7[mask]=coeff
assert len(L7)==11440

J16={}
for p in range(165):
 z=defaultdict(Fraction)
 for a,av in J2[p].items():
  for b,bv in L7.items():
   if not a&b:z[a|b]+=av*bv*wedge_sign(a,b)
 J16[p]={m:v for m,v in z.items() if v}
 assert J16[p] and all(m.bit_count()==16 for m in J16[p])
assert J16[hi]

# Independent full intertwining check after Lefschetz transport. Since the
# abstract Lambda^3 V is irreducible and J16 is nonzero, rank is exactly 165.
for p in range(165):
 for r in range(5):
  for direction in (-1,1):
   expect={}
   for q,a in step_field({p:Fraction(1)},r,direction).items():
    expect=sub(expect,J16[q],-a)
   assert step_spin(J16[p],r,direction)==expect

out=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P06"
def encode(family,magic):
 blob=bytearray(magic+struct.pack("<I",165))
 for p in range(165):
  terms=sorted(family[p].items())
  denominator=lcm(*(v.denominator for _,v in terms))
  assert 0<denominator<(1<<63)
  blob.extend(struct.pack("<Iq",len(terms),denominator))
  for mask,value in terms:
   numerator=value.numerator*(denominator//value.denominator)
   assert -(1<<63)<=numerator<(1<<63)
   blob.extend(struct.pack("<Iq",mask,numerator))
 return bytes(blob)
payload2=encode(J2,b"P06A3TH2")
payload16=encode(J16,b"P06A3T16")
(out/"actual-image-a3-theta2-full.bin").write_bytes(payload2)
(out/"actual-image-a3-theta16-full.bin").write_bytes(payload16)
report={
 "schema":"p06-a3-first-full-theta16-embedding-v1",
 "vector_basis":V,
 "field_basis":"lexicographic exterior triples of vector_basis",
 "highest_field_column":hi,
 "highest_source_theta2":[[m,int(v)] for m,v in sorted(seed.items())],
 "lefschetz_divided_power":7,
 "source_theta2_columns":165,
 "source_theta16_columns":165,
 "theta2_nnz":sum(len(v) for v in J2.values()),
 "theta16_nnz":sum(len(v) for v in J16.values()),
 "theta16_max_column_nnz":max(map(len,J16.values())),
 "theta16_max_abs_rational":list((lambda x:(x.numerator,x.denominator))(max(abs(v) for col in J16.values() for v in col.values()))),
 "theta2_max_denominator":max(v.denominator for col in J2.values() for v in col.values()),
 "theta16_max_denominator":max(v.denominator for col in J16.values() for v in col.values()),
 "root_intertwining_checks_theta2":165*5*2,
 "root_intertwining_checks_theta16":165*5*2,
 "theta2_payload_sha256":hashlib.sha256(payload2).hexdigest(),
 "theta16_payload_sha256":hashlib.sha256(payload16).hexdigest(),
 "scope":"First of two theta16 00100 copies, in complex weight basis. No old physical-coordinate join, gauge Ward, source constraint membership, or null retention.",
}
(out/"actual-image-a3-theta16-full.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
print(json.dumps(report,indent=2,sort_keys=True))
