#!/usr/bin/env python3
"""Exact vector and four-form pair coherence for the selected Cartan presentation."""
import json,shutil,subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_scalar_pair_coherence as X
J,T,L,N,B,S,PT,cl=X.J,X.T,X.L,X.N,X.B,X.S,X.PT,X.cl
O=T.O;h=J.h;lin=L.lin;d=T.d;D=T.D
maps=cl.pc.label_maps()[:8]
plain=[{(a,i):c for i,v in enumerate(m) for a,c in v.items()} for m in maps]
spin=[tuple(cl.pc.spinlift(m,u) for u in range(256)) for m in maps]
radial=lru_cache(None)(lambda s,m:tuple(B.exterior(m,maps[s]).items()))
Vact=[O.matrix(g) for g in plain]
Uact=[J.pairrep(g) for g in plain]
def highest(w):
 from itertools import combinations_with_replacement
 W=[x[1:] for x in cl.gram.W[:16]]
 bs=[(i,j) for i,j in combinations_with_replacement(range(16),2) if tuple(a+b for a,b in zip(W[i],W[j]))==w]
 rows=defaultdict(lambda:defaultdict(int))
 for c,(i,j) in enumerate(bs):
  for s,g in enumerate(maps[:4]):
   for a,v in g[i].items():rows[s,*sorted((a,j))][c]+=v
   for b,v in g[j].items():rows[s,*sorted((i,b))][c]+=v
 rank,ker=cl.exact_kernel(rows,len(bs));assert len(ker)==1
 z=defaultdict(F)
 for (i,j),c in zip(bs,ker[0]):
  if c:
   if i==j:z[i,j]=F(c)
   else:z[i,j]=z[j,i]=F(c,2)
 return z
def lr_act(x,tag,s):
 out=defaultdict(F)
 for (r,u,m,e),v in x.items():
  for k,b in spin[s][u].items():out[r,k,m,e]+=b*v
  for q,b in radial(s,m):out[r,u,q,e]+=b*v
  if tag=='V':
   a,k=divmod(e,16)
   for (t,l),b in Vact[s][a,k].items():out[r,u,m,16*t+l]+=b*v
  else:
   for k,b in Uact[s][e].items():out[r,u,m,k]+=b*v
 return B.clean(out)
def recover(x,tag,r):
 a=0 if r else 8
 vals={a:{k:v for k,v in x.items() if k[0]==r}}
 Q=[a]
 for i in Q:
  for s,g in enumerate(maps):
   for j,c in g[i].items():
    if j in vals:continue
    vals[j]={k:F(v,c) for k,v in lr_act(vals[i],tag,s).items()}
    Q.append(j)
 assert len(vals)==16
 return vals
def contracts(w,x,typ,normal=False):
 out=defaultdict(F)
 # symmetric w includes both ordered terms; R_j H_i etc supply a factor two.
 per=defaultdict(list)
 for (i,j),c in w.items():
  if typ=='R': per[j].append((i,c*h[j]*2))
  else: per[i].append((j,c*h[i]*2))
 for (r,u,m,e),a in x.items():
  s,k=divmod(e,16); q=15-k
  for i,c in per[q]:
   v=c*a
   if typ=='R':
    if normal:
     j=15-i
     if j in m:
      t=m.index(j)
      out[r,u,m[:t]+m[t+1:],s]+=v*h[i]*(-1)**(t+u.bit_count())
    elif i not in m:
     mm=(i,)+m
     out[r,u,tuple(sorted(mm)),s]+=v*cl.pc.sign(mm)*(-1)**u.bit_count()
   else:
    pts=((k,J.A[i][k].get(s,0)) for k in range(9)) if typ=='A' else ((k,J.Bret[i].get((s,k),0)) for k in range(16))
    for t,b in pts:
     if b:out[r,u,m,t]+=v*b
 return B.clean(out)
def kact(w,p):
 M=defaultdict(F)
 for (i,j),c in w.items():
  for s in range(16):
   for v in range(9):
    b=J.Bret[j].get((v,s),0)
    if b:
     for a,d in J.A[i][v].items():M[a,s]+=2*c*b*d
  if i+j==15:
   for a in range(16):M[a,a]-=2*c*h[i]
 out=defaultdict(F)
 for (r,u,m,a),c in p.items():
  for s in range(16):
   if M[a,s]:out[r,u,m,s]+=c*M[a,s]
 return B.clean(out)
def da(x,i):
 out=defaultdict(F)
 for (_,u,m,e),v in x.items():
  for w,c in cl.pc.g(i,u).items():out[0,w,m,e]+=c*v
 return B.clean(out)
def dr(x,i,norm=False):
 out=defaultdict(F)
 for (_,u,m,e),v in x.items():
  if norm:
   j=15-i
   if j in m:
    k=m.index(j)
    out[1,u,m[:k]+m[k+1:],e]-=v*h[i]*(-1)**(k+u.bit_count())
  elif i not in m:
   q=(i,)+m
   out[1,u,tuple(sorted(q)),e]+=v*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
def at_lambda(w,c0,c1,a):
 R=lambda x,normal=False:contracts(w,x,'R',normal)
 HA=lambda x:contracts(w,x,'A')
 HB=lambda x:contracts(w,x,'B')
 return [lin([-1],[R(c0)]),lin([-1,-1,-1],[R(c1),R(c0,True),HA(a)]),
         lin([-1,-1],[R(a),HB(c0)])]
def recover_g(a,b):
 return lin([F(-1,2*h[8]),F(-1,2*h[8])],[da(b,8),da(a,7)])
def test(lab,w,recon,build):
 (q,c0,c1),(s0,s1,a),(p0,p1)=build
 A0=at_lambda(w,*[k[0][8] for k in recon])
 A1=at_lambda(w,*[k[0][7] for k in recon])
 g0,g1,gs=[recover_g(a,b) for a,b in zip(A0,A1)]
 bad=[]
 for r in range(2):
  for i in range(16):
   vals=at_lambda(w,*[k[r][i] for k in recon])
   Y=[da(x,i) if not r else dr(x,i) for x in (g0,g1,gs)]
   if r:Y[1]=lin([1,1],[Y[1],dr(g0,i,True)])
   fail=[len(lin([1,-1],[x,y])) for x,y in zip(vals,Y)]
   if any(fail):bad.append((r,i,fail))
 assert not bad,(lab,bad)
 R=lambda x,normal=False:contracts(w,x,'R',normal)
 HA=lambda x:contracts(w,x,'A')
 HB=lambda x:contracts(w,x,'B')
 Fve=[lin([-1,1],[R(q),HA(s0)]),lin([-1,1],[R(q,True),HA(s1)])]
 Fvs=[lin([-1],[R(c0)]),lin([-1,-1,-1],[R(c1),R(c0,True),HA(a)]),lin([-1],[R(c1,True)])]
 Fxe=[lin([1,-1],[kact(w,p0),R(s0)]),lin([1,-1,-1,1],[kact(w,p1),R(s1),R(s0,True),HB(q)]),lin([-1],[R(s1,True)])]
 Fxs=[lin([-1,-1],[R(a),HB(c0)]),lin([-1,-1],[R(a,True),HB(c1)])]
 dds=X.shift_d([g0,g1]); dss=X.shift_d([gs])
 assert dds[:2]==Fvs[:2] and dss[0]==Fxs[0]
 gev=lin([1,-1],[dds[2],Fvs[2]])
 ges=lin([1,-1],[dss[1],Fxs[1]])
 assert X.shift_d([gev])==Fve
 assert X.eq(*[(i,1,v) for i,v in enumerate(X.shift_d([ges]))],*[(i,-1,v) for i,v in enumerate(Fxe)])
 return {
   'highest_pair':[(i,j,str(c)) for (i,j),c in sorted(w.items())],
   'lambda_coefficients_checked':32,
   'parameter_low_order_equations_per_lambda':3,
   'support':dict(G_sV0=len(g0),G_sV1=len(g1),G_sU=len(gs),G_eV=len(gev),G_eU=len(ges)),
   'second_homotopy_evaluation_sha256':{k:X.value_sha(v) for k,v in
        [('sV0',g0),('sV1',g1),('sChi0',gs),('eV',gev),('eChi',ges)]},
   'all_four_slot_equations_verified':True,
 }

def pair_lie(x,g):
 out=defaultdict(F)
 for (i,j),c in x.items():
  for k,v in g[i].items():out[k,j]+=c*v
  for k,v in g[j].items():out[i,k]+=c*v
 return B.clean(out)


def insert_row(x,pivot):
 x=x.copy()
 while x:
  k=min(x); c=x[k]
  if k not in pivot:
   pivot[k]={j:v/c for j,v in x.items()}
   return True
  for j,v in pivot[k].items():
   w=x.get(j,0)-c*v
   if w:x[j]=w
   else:x.pop(j,None)
 return False


def orbit(seed,expect):
 pivot={}
 assert insert_row(seed,pivot)
 queue=[seed]
 for x in queue:
  for g in maps:
   y=pair_lie(x,g)
   if insert_row(y,pivot):
    queue.append(y)
    assert len(queue)<=expect
 assert len(queue)==expect
 return queue


def covariant_maps():
 # These are maps on the input families, dual to the spectator actions.
 def input_matrix(xs):
  return {(i,j):-c for i,z in enumerate(xs) for j,c in z.items() if c}
 def multiply(a,b):
  out=defaultdict(F)
  for (i,j),c in a.items():
   for (k,l),d in b.items():
    if j==k:out[i,l]+=c*d
  return B.clean(out)
 def ax(x,y):
  out=defaultdict(F)
  for k,v in x.items():out[k]+=v
  for k,v in y.items():out[k]-=v
  return B.clean(out)
 A=[{(s,v):x for v,sc in a.items() for s,x in sc.items() if x} for a in J.A]
 Bm=J.Bret
 checks=0
 for g,op in zip(plain,maps):
  V=input_matrix(N.dual(g))
  U=input_matrix(J.lowcols(g))
  for i,m in enumerate(op):
   y=defaultdict(F);z=defaultdict(F)
   for j,x in m.items():
    for k,v in A[j].items():y[k]+=x*v
    for k,v in Bm[j].items():z[k]+=x*v
   assert ax(multiply(U,A[i]),multiply(A[i],V))==B.clean(y)
   assert ax(multiply(V,Bm[i]),multiply(Bm[i],U))==B.clean(z)
   checks+=2
 return checks


def main():
 spec=(('vector',(2,0,0,0),9),('four_form',(2,2,2,2),126))
 p0={(i,15-i):h[i] for i in range(16)}
 assert all(not pair_lie(p0,g) for g in maps)
 joint={}
 assert insert_row(p0,joint)
 pairs={}
 for lab,w,n in spec:
  b=highest(w)
  assert all(not pair_lie(b,g) for g in maps[:4])
  for y in orbit(b,n):assert insert_row(y,joint)
  pairs[lab]=b
 assert len(joint)==136
 cov=covariant_maps()
 with TemporaryDirectory(prefix='p05-nonscalar-pairs-') as tmp:
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  exe=str(Path(tmp)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  build=X.build(exe)
 (q,c0,c1),(s0,s1,a),(p0,p1)=build
 vals=[[recover(y,t,r) for r in range(2)] for y,t in ((c0,'V'),(c1,'V'),(a,'U'))]
 result={}
 for lab,_,_ in spec:
  result[lab]=test(lab,pairs[lab],vals,build)
 print(json.dumps({
  'schema':'p05-full32-cartan-nonscalar-pair-coherence-v1',
  'scalar_receipt_sha256':'259ef959129afb78e72db6ed2228c08dc0bc42d785182e669d89d8308b4e2d5e',
  'compact_A_B_intertwining_identity_checks':cov,
  'symmetric_charge_pair_orbit_dimensions':[1,9,126],
  'symmetric_charge_pair_joint_rank':len(joint),
  'nonscalar_components':result,
  'scope':'All symmetric charge pairs on the fixed trait presentation up to second homotopy; not strict, higher, or off-shell closure.'
 },indent=2))


if __name__=='__main__':
 main()
