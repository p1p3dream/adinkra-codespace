#!/usr/bin/env python3
"""Exact parameter-readout obstruction for descent of the pinned pullback."""
import json,runpy
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_rotation_gauge_second_order as S
N=S.N;L=S.L;B=S.B;cl=B.cl;ct=B.ct;PT=ct.POINT
# Literal vector z indexed by spectator b (dual input vector).
Z=S.Z
h=cl.pc.metric_signs()
profiles=[]
def rotations():
 out=defaultdict(F)
 for a,(word,T) in enumerate(N.V):
  ss=N.mixed(PT,T)
  M=defaultdict(F)
  for c,g in zip(ss,N.gs):
   if c:
    for k,v in g.items():M[k]+=c*v
  cols=[{i:c for (i,j),c in M.items() if j==k and c} for k in range(16)]
  spin=[cl.pc.spinlift(cols,u) for u in range(256)]
  spec=N.dual(M)
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,cols).items())
  TT={i:[] for i in range(16)}
  for (j,i),c in T.items():TT[i-16].append((j,c))
  for (r,u,m,b),v in Z.items():
   if r:
    for q,c in spin[u].items():out[r-1,q,m,9*a+b]+=c*v
    for mq,c in ext(m):out[r-1,u,mq,9*a+b]+=c*v
    for bb,c in spec[b].items():out[r-1,u,m,9*a+bb]+=c*v
    out[r-1,u,m,9*a+b]+=((2-r)*ss[36]+r*ss[37])*v
   for i,tt in TT.items():
    for j,c in tt:
     if j in m:continue
     q=(j,)+m
     for w,s in cl.pc.g(15-i,u).items():
      out[r,w,tuple(sorted(q)),9*a+b]-=F(c*h[i]*s,2)*v*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
maps=cl.pc.label_maps()[:8]
plain=[{(i,j):c for j,a in enumerate(m) for i,c in a.items()} for m in maps]
VM=[N.dual(x) for x in plain]
def metric():
 rows=defaultdict(lambda:defaultdict(F))
 for a,M in enumerate(VM):
  for i in range(9):
   for j in range(9):
    for k,v in M[i].items():rows[a,i,j][9*k+j]+=v
    for k,v in M[j].items():rows[a,i,j][9*i+k]+=v
 rank,ker=cl.exact_kernel(rows,81)
 assert rank==80 and len(ker)==1 and ker[0][0]
 G={i:F(x,ker[0][0]) for i,x in enumerate(ker[0]) if x}
 inv={}
 for j in range(9):
  rows={i:{**{k:G.get(9*i+k,0) for k in range(9)},9:-(i==j)} for i in range(9)}
  _,v=cl.exact_kernel(rows,10);assert len(v)==1 and v[0][-1]
  for i,a in enumerate(v[0][:-1]):
   if a:inv[9*i+j]=F(a,v[0][-1])
 return G,inv
def project(x,G,inv):
 tr=defaultdict(F);sy=defaultdict(F);an=defaultdict(F)
 for (r,u,m,e),c in x.items():
  a,b=divmod(e,9)
  tr[r,u,m]+=G.get(e,0)*c
  sy[r,u,m,e]+=c/2;sy[r,u,m,9*b+a]+=c/2
  an[r,u,m,e]+=c/2;an[r,u,m,9*b+a]-=c/2
 sc={(r,u,m,e):c*v/9 for (r,u,m),c in tr.items() for e,v in inv.items() if c}
 st=L.lin([1,-1],[B.clean(sy),sc])
 out=[sc,st,B.clean(an)]
 assert L.lin([1,1,1],out)==x
 for expr in (st,out[2]):
  t=defaultdict(F)
  for (r,u,m,e),c in expr.items():t[r,u,m]+=G.get(e,0)*c
  assert not B.clean(t)
 return out
def d(x):return L.d(x,PT)
def param_basis(r):
 j=1;n=15+r
 wgt=tuple(a+b for a,b in zip(cl.gram.W[0][1:],(0,0,0,0)))
 WW=[tuple(x+y for x,y in zip(N.vw[a],N.vw[b])) for a in range(9) for b in range(9)]
 ex=cl.radical_masks(n)
 bs=[(u,m,e) for e in range(81) for u in range(256) if u.bit_count()%2==(j-n)%2
     for m in ex.get(tuple(a+b-c for a,b,c in zip(wgt,L.weights[u],WW[e])),())]
 spins=[[cl.pc.spinlift(M,u) for u in range(256)] for M in maps]
 def act(x,s):
  out=defaultdict(F)
  for (u,m,e),v in x.items():
   a,b=divmod(e,9)
   for w,c in spins[s][u].items():out[w,m,e]+=v*c
   for q,c in B.exterior(m,maps[s]).items():out[u,q,e]+=v*c
   for p,c in VM[s][a].items():out[u,m,9*p+b]+=v*c
   for p,c in VM[s][b].items():out[u,m,9*a+p]+=v*c
  return B.clean(out)
 rows=defaultdict(dict)
 for i,k in enumerate(bs):
  for s in range(4):
   for q,c in act({k:F(1)},s).items():rows[s,*q][i]=c
 rank,ker=cl.exact_kernel(rows,len(bs))
 assert len(ker)==(8,2)[r]
 profiles.append((r,len(bs),len(ker)))
 ktarget=0 if r else 8
 out=[]
 for k in ker:
  vals={0:{p:F(x) for p,x in zip(bs,k) if x}}
  while len(vals)<16:
   o=len(vals)
   for a,v in list(vals.items()):
    for s in range(4,8):
     for j,c in maps[s][a].items():
      if j not in vals:vals[j]={p:x/c for p,x in act(v,s).items()}
   assert len(vals)>o
  for i,v in vals.items():
   for s in range(8):
    want=L.lin(list(maps[s][i].values()),[vals[j] for j in maps[s][i]])
    assert act(v,s)==want
  out.append({(r,*k):v for k,v in vals[ktarget].items()})
 return out

def dimensions():
 with redirect_stdout(StringIO()):
  C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
 Ct=C['Counter']; V=C['V']
 sy=C['power'](V,2)
 sy.subtract({0:1})
 an=C['power'](V,2,True)
 def mult(j,r,ty):
  m=min(r,j-r)
  R=C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],1-r,True)),ty)
  return sum((-1)**i*C['mult'](C['tensor'](R,C['symV'](m-i)),
              tuple(j+2*(k<i) for k in range(4))) for i in range(m+1))
 return [[sum(mult(j,r,T) for r in range(2)) for j in (1,2,3)]
          for T in (Ct({0:1}),sy,an)]


def main():
 import hashlib
 tag='84d2736dbfd4e3f4fd9474a0f5aae8f798376a73beb05c094d30c14c89246bf5'
 data=(L.P05/'p05_full32_cartan_null_rotation_obstruction-20261203.json').read_bytes()
 assert hashlib.sha256(data).hexdigest()==tag
 old=json.loads(data)
 assert all(F(a[-1])==Z.get((r,u,tuple(m),e),0)
    for (r,u,m,e),a in zip(old['literal_obstruction_minor']['rows'],
                          old['literal_obstruction_minor']['matrix']))
 assert not d(Z)
 Y=rotations()
 assert Y and not d(Y)
 G,I=metric()
 dims=dimensions()
 assert dims[:2]==[[1,2,0],[4,4,1]]
 cols=[v for r in range(2) for v in param_basis(r)]
 out=[]
 for k,T in enumerate(project(Y,G,I)):
  C=[project(a,G,I)[k] for a in cols]
  X=[d(a) for a in C]
  assert not d(T)
  source_rank=B.rank(B.matrix(C),len(C))
  r1=B.rank(B.matrix(X),len(X))
  r2=B.rank(B.matrix([*X,T]),len(X)+1)
  assert source_rank==dims[k][0]
  assert (r1,r2)==[(1,2),(3,3),(4,4)][k]
  q={'isotype':(1,44,36)[k],'closed_literal_support':len(T),
     'degree_one_rank':r1,'degree_one_augmented_rank':r2}
  if r1==r2:
   co=L.solve(X,T)
   prim=L.lin(co,C)
   assert d(prim)==T
   q['exact_primitive_coefficients']=list(map(str,co))
   q['primitive_support']=len(prim)
  else:
   q['exact_augmented_minor']=B.rank_minor(B.matrix([*X,T]),len(X)+1,r2)
  out.append(q)
 print(json.dumps({
     'schema':'p05-full32-cartan-null-lorentz-parameter-screen-v1',
     'input_rotation_sha256':tag,'input_first_trait_sha256':S.FIRST_SHA,
     'retained_parameter_support':len(Z),'actual_N_prime_z_support':len(Y),
     'Cartan_orbit_point':PT,
     'compact_vector_metric':[(i,str(c)) for i,c in sorted(G.items())],
     'character_panels_ghost_one_two_three':dict(zip((1,44,36),dims)),
     'global_degree_one_highest_spaces':profiles,
     'results':out,
     'scope':'Obstruction to null Lorentz descent preserving the selected relative parameter readout. No universal no-go.'
 },indent=2))


if __name__=='__main__':
 main()
