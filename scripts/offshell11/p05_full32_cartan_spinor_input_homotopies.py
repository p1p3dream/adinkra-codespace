#!/usr/bin/env python3
"""Exact spinor-input presentation homotopies on the pinned Cartan trait."""
import subprocess,array,math,json,shutil,runpy
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_omega_trace_length_one as Q
T=Q.T;L,N,B,S,PT=Q.L,Q.N,Q.B,Q.S,Q.PT;cl=B.cl;O=T.O
h=cl.pc.metric_signs()
# A_i sends the input vector to the U-coordinate family dual to the low
# spectator basis. In these labels the invariant charge bilinear is h.
A=[defaultdict(dict) for _ in range(16)]
for s,ev in enumerate(T.bases[:16]):
 for (v,k),a in ev.items():
  i=15-k
  A[i][v][s]=a*h[i]
def gamma_left():
 K=defaultdict(lambda:defaultdict(F))
 for v in range(9):
  for i in range(16):
   for j in range(i,16):
    for s,c in A[j][v].items():K[v,i,j][16*i+s]+=c
    for s,c in A[i][v].items():K[v,i,j][16*j+s]+=c
 K={k:B.clean(v) for k,v in K.items() if B.clean(v)}
 rr={k:i for i,k in enumerate(K)}
 rank,_=cl.exact_kernel(K,256)
 assert rank==256
 # B_i(v,s) is the unique solution of B_i A_j+B_j A_i=2h_ij.
 OUT=[{} for _ in range(16)]
 for v in range(9):
  y={(b,i,j):F(2*h[i]) for (b,i,j) in K if b==v and i+j==15}
  aug={k:{**r,**({256:-y[k]} if k in y else {})} for k,r in K.items()}
  rank,ker=cl.exact_kernel(aug,257)
  assert rank==256 and len(ker)==1 and ker[0][-1]
  k=ker[0]
  for i in range(16):
   for s in range(16):
    if k[16*i+s]:OUT[i][v,s]=F(k[16*i+s],k[-1])
 for a in range(9):
  for b in range(9):
   for i in range(16):
    for j in range(16):
     x=sum(OUT[i].get((a,s),0)*A[j][b].get(s,0)+OUT[j].get((a,s),0)*A[i][b].get(s,0) for s in range(16))
     assert x==(2*h[i] if a==b and i+j==15 else 0)
 return OUT,K
Bret,K=gamma_left()
profiles=[]
def lowcols(g):
 trans=O.spec_mat(g)
 return trans[:16]
def pairrep(M):
 U=[{i:c for (i,j),c in M.items() if j==u and c} for u in range(16)]
 V=lowcols(M)
 return [B.clean({**{16*y+i:c for y,c in V[s].items() if y!=s},
        **{16*s+j:c for j,c in U[i].items() if i!=j},
        16*s+i:V[s].get(s,0)+U[i].get(i,0)}) for s in range(16) for i in range(16)]
wts=[tuple(x+y for x,y in zip(O.wfull[s],cl.gram.W[i][1:])) for s in range(16) for i in range(16)]
rootids=T.T.group_ids
def rootdata(pt,ids):
 ans=[]
 for i in ids:
  g=L.gs[i]
  assert all(not g.get((x,j%16),0) for j,c in pt for x in range(16))
  rad=[{a:c for (a,b),c in g.items() if b==j} for j in range(16)]
  spin=[{i:int(2*c) for i,c in cl.pc.spinlift(rad,u).items()} for u in range(256)]
  mat=pairrep(g);den=math.lcm(*(c.denominator for row in mat for c in row.values()))
  ans.append((rad,spin,mat,2*den))
 return ans
gr=[rootdata(p,ids) for p,ids in zip((PT,PT[1:],PT[:1]),rootids)]
def ext(m,rad):
 return B.exterior(m,rad)
def basis(r,k,exe):
 n=14+r;a=1-r
 wt=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 ex=cl.radical_masks(n)
 bs=[(r,u,m,e) for e,w in enumerate(wts) for u in range(256) if u.bit_count()%2==(1-n)%2
     for m in ex.get(tuple(x+y-z for x,y,z in zip(wt,L.weights[u],w)),())]
 rows=defaultdict(lambda:defaultdict(int))
 for i,(rad,spin,mat,den) in enumerate(gr[2 if r else 1]):
  @lru_cache(None)
  def rd(m):return list(ext(m,rad).items())
  for c,(_,u,m,e) in enumerate(bs):
   for v,y in spin[u].items():rows[i,v,m,e][c]+=y*(den//2)
   for q,y in rd(m):rows[i,u,q,e][c]+=den*y
   for s,y in mat[e].items():rows[i,u,m,s][c]+=int(den*y)
 rows=[z for v in rows.values() if (z:=B.clean(v))]
 profiles.append((r,len(bs),len(rows),k))
 buff=array.array('i',[65521,len(bs),len(rows)])
 for v in sorted(rows,key=len):
  buff.append(len(v))
  for j,c in sorted(v.items()):buff.extend((j,c%65521))
 raw=subprocess.run([exe,str(k)],input=buff.tobytes(),capture_output=True,check=True)
 aa=array.array('i');aa.frombytes(raw.stdout)
 assert aa[0]==k,(r,aa[0],k)
 Ans=[];pos=1+k
 for i in range(k):
  m=aa[pos]
  w={aa[t]:B.small_lift(aa[t+1]) for t in range(pos+1,pos+2*m,2)}
  den=math.lcm(*(v.denominator for v in w.values()))
  wf={t:int(den*v) for t,v in w.items()}
  assert all(not sum(c*wf.get(j,0) for j,c in z.items()) for z in rows)
  Ans.append({bs[t]:v for t,v in w.items()})
  pos+=1+2*m
 assert pos==len(aa)
 return Ans
def R(X,is_M=False):
 out=defaultdict(F)
 for (r,u,m,s),v in X.items():
  if is_M:
   for i,a in enumerate(m):
    out[r,u,m[:i]+m[i+1:],16*s+a]+=v*(-1)**(i+u.bit_count())
  else:
   for i in range(16):
    if i not in m:
     q=(i,)+m
     out[r,u,tuple(sorted(q)),16*s+(15-i)]+=v*h[i]*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
def ret(X):
 out=defaultdict(F)
 for (r,u,m,v),c in X.items():
  for i in range(16):
   for s in range(16):
    b=Bret[i].get((v,s),0)
    if b:out[r,u,m,16*s+(15-i)]+=c*b*h[i]
 return B.clean(out)
def build(exe):
 second=T.A.read('rotation_gauge_second_order',T.A.SECOND)
 Y=T.A.read('omega_trace_length_one','350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001')
 D0=T.d;D=T.D
 U=[v for r,q in enumerate((20,25,8)) for v in N.panel(2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
 u=L.lin(map(F,second['first_order']['particular_coefficients']),U);z=S.Z
 C=[v for r in range(2) for v in T.basis(1,r,exe)]
 a0=Q.trace(L.lin(map(F,Y['first_cleanup_coefficients_before_trace_projection']),C))
 p0=L.lin([1,-1],[D(a0),Q.trace(L.lin([1,1],[T.both(u,False),T.both(z,True)]))])
 p1=L.lin([-1],[Q.trace(T.both(u,True))])
 assert [T.A.digest(p0),T.A.digest(p1)]==Y['primitive_evaluation_sha256']
 return z,u,p0,p1,D(u)

def solve(exe):
 z,u,p0,p1,w=build(exe)
 chi0=Q.trace(T.both(w,False))
 chi1=Q.trace(T.both(w,True))
 Y0=R(chi0)
 Y1=L.lin([1,1,-1],[R(chi1),R(chi0,True),ret(w)])
 Y2=R(chi1,True)
 Z0=L.lin([1,1],[R(p0),ret(z)])
 Z1=L.lin([1,1,1],[R(p1),R(p0,True),ret(u)])
 Z2=R(p1,True)
 assert Z0 and not T.d(Z0)
 with redirect_stdout(StringIO()):
  C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
 G=C['Counter'](C['U']);T0=C['tensor'](G,G)
 DD=[C['mult'](C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],2-r,True)),T0),
               (1,1,1,1)) for r in range(2)]
 assert DD==[40,18]
 X=[v for r,k in enumerate(DD) for v in basis(r,k,exe)]
 Y=[T.d(v) for v in X]
 aug=B.matrix([*Y,Z0])
 rank=B.rank(aug,len(X)+1)
 r0=B.rank(B.matrix(Y),len(X))
 assert r0==rank==49
 coeff=L.solve(Y,Z0)
 s0=L.lin(coeff,X);assert T.d(s0)==Z0
 e0=L.lin([1,-1],[T.D(s0),Z1]);e1=L.lin([-1],[Z2])
 # Check both full regular equations, not only their leading orders.
 assert T.d(e0)==Y0
 assert L.lin([1,1],[T.D(e0),T.d(e1)])==Y1
 assert T.D(e1)==Y2
 assert L.lin([1,1],[Z1,e0])==T.D(s0)
 assert not L.lin([1,1],[Z2,e1])
 return {
  'schema':'p05-full32-cartan-spinor-input-homotopies-v1',
  'compact_Cartan_point':PT,
  'trace_input_receipt':'350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001',
  'charge_normalization':'{R_i(delta),R_j(delta)}=2*delta*h_ij',
  'undoubled_h_nonzero_entries':[(i,15-i,h[i]) for i in range(16)],
  'gamma_solve_rank':256,'gamma_solve_nonzero_rows':len(K),
  'ordered_vector_anticommutator_coefficients_checked':16*16*9*9,
  'B_i_matrix_sparse':[[(v,s,str(c)) for (v,s),c in sorted(col.items())] for col in Bret],
  'null_spinor_input_yield_support':len(Z0),
  'global_degree_one_bidegree_dimensions':DD,
  'stabilizer_profiles':profiles,
  'degree_one_rank':r0,'degree_one_augmented_rank':rank,
  'H_s_constant_coefficients':list(map(str,coeff)),
  'H_e_evaluation_sha256_by_delta_degree':[T.A.digest(v) for v in (e0,e1)],
  'H_s_evaluation_sha256':T.A.digest(s0),
  'H_e_support':[len(e0),len(e1)],'H_s_support':len(s0),
  'checked_H_e_polynomial_degrees':[0,1,2],'checked_H_s_polynomial_degrees':[0,1,2],
  'scope':'Individual odd charge homotopies for all spinor inputs on the pinned trait; bracket coherence not tested.'
 }


def main():
 with TemporaryDirectory(prefix='p05-cartan-spinor-inputs-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':
 main()
