#!/usr/bin/env python3
"""Exact full-trait primitive of the selected traceless radical partner."""
import json,array,subprocess,math,shutil,runpy
from contextlib import redirect_stdout
from io import StringIO
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import p05_full32_cartan_omega_radical_traceless as T
O=T.O; A=O.A; S=A.S; L=A.L; N=A.N; B=A.B; cl=B.cl; PT=B.ct.POINT
sources=T.simp; wts=T.wts; from_e=T.from_e; labs=T.labs; bylabel=O.bylabel; bases=O.bases
P=65521
dims={1:(12,3),3:(43,26)}
profiles=[]
def basis(count,r,exe):
 j=1;n=16-count+r;a=j-r
 W=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 ex=cl.radical_masks(n)
 bs=[(r,u,m,e) for e,we in enumerate(wts) for u in range(256) if u.bit_count()%2==(j+1-n)%2
              for m in ex.get(tuple(x+y-z for x,y,z in zip(W,L.weights[u],we)),())]
 rows=defaultdict(lambda:defaultdict(int))
 gr=sources[0 if r and a else (2 if r else 1)]
 @lru_cache(None)
 def ext(si,m):return tuple(B.exterior(m,gr[si][0]).items())
 for si,(rad,spin,eact) in enumerate(gr):
  for i,(_,u,m,e) in enumerate(bs):
   for h,c in spin[u].items():rows[si,h,m,e][i]+=c
   for q,c in ext(si,m):rows[si,u,q,e][i]+=2*c
   for q,c in eact[e].items():rows[si,u,m,q][i]+=c
 rows=[z for v in rows.values() if (z:=B.clean(v))]
 k=dims[count][r]
 profiles.append([count,r,len(bs),len(rows),k])
 buf=array.array('i',[P,len(bs),len(rows)])
 for v in sorted(rows,key=len):
  buf.append(len(v))
  for h,c in sorted(v.items()):buf.extend((h,c%P))
 dat=subprocess.run([exe,str(k)],input=buf.tobytes(),capture_output=True,check=True)
 aa=array.array('i');aa.frombytes(dat.stdout)
 assert aa[0]==k,(count,r,aa[0],k)
 c=1+k; Ans=[]
 for i in range(k):
  m=aa[c]; q={aa[p]:B.small_lift(aa[p+1]) for p in range(c+1,c+2*m,2)}
  h=math.lcm(*(x.denominator for x in q.values()))
  qi={i:int(x*h) for i,x in q.items()}
  assert all(not sum(c*qi.get(j,0) for j,c in z.items()) for z in rows)
  Ans.append({bs[i]:x for i,x in q.items()})
  c+=1+2*m
 assert c==len(aa)
 return Ans
def both(x,mult):
 z=defaultdict(F);h=cl.pc.metric_signs()
 for (r,u,m,e),v in x.items():
  if mult:
   for i,p in enumerate(m):
    z[r,u,m[:i]+m[i+1:],from_e[e,p]]+=v*(-1)**(i+u.bit_count())
  else:
   for i in range(16):
    if i not in m:
     q=(i,)+m
     z[r,u,tuple(sorted(q)),from_e[e,15-i]]+=v*h[i]*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(z)
def high(x):
 z=defaultdict(F)
 for (r,u,m,e),v in x.items():
  for i,c in bylabel[labs[e]].items():
   if i>=16:z[r,u,m,i]+=c*v
 return B.clean(z)
def raw(x):
 z=defaultdict(F)
 for (r,u,m,e),v in x.items():
  for j,c in bases[e].items():z[r,u,m,from_e[j]]+=c*v
 return B.clean(z)
def d(x):return L.d(x,PT)
def D(x):return S.normal(x)
def ensure(x,cols):
 rows=B.matrix([*cols,x])
 rank,ker=cl.exact_kernel(rows,len(cols)+1)

 k=next((k for k in ker if k[-1]),None)
 if k is None:raise AssertionError('inconsistent clean-up equation')
 return [F(-v,k[-1]) for v in k[:-1]], [p[:-1] for p in ker if not p[-1]],rank
def solve(exe):
 rec=A.read('rotation_gauge_second_order',A.SECOND)
 U=[v for r,q in enumerate((20,25,8)) for v in N.panel(2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
 u=L.lin(map(F,rec['first_order']['particular_coefficients']),U)
 assert A.digest(u)==rec['first_order']['particular_evaluation_sha256']
 z=S.Z
 om=D(u)
 Rz=raw(high(both(z,False)))
 RuM=raw(high(L.lin([1,1],[both(u,False),both(z,True)])))
 Mu=raw(high(both(u,True)))
 assert not d(Rz) and not L.lin([1,1],[d(RuM),D(Rz)])
 B0=[v for r in range(2) for v in basis(1,r,exe)]
 c0,K,rank0=ensure(Rz,[d(v) for v in B0])
 assert rank0==12 and len(K)==3
 b0=L.lin(c0,B0)
 assert d(b0)==Rz
 B1=[v for r in range(2) for v in basis(3,r,exe)]
 a1,_,rank1=ensure(L.lin([1,-1],[RuM,D(b0)]),[*[d(v) for v in B1],*[D(L.lin(k,B0)) for k in K]])
 assert rank1==60
 c1=a1[:len(B1)]
 c0=[
      x+sum(a*k[i] for a,k in zip(a1[len(B1):],K)) for i,x in enumerate(c0)]
 b0=raw(high(L.lin(c0,B0)));b1=raw(high(L.lin(c1,B1)))
 assert d(b0)==Rz
 assert L.lin([1,1],[d(b1),D(b0)])==RuM
 q=high(L.lin([-1,1],[Mu,D(b1)]))
 assert d(q)==high(both(om,False))
 assert D(q)==high(both(om,True))
 return {
    'schema':'p05-full32-cartan-omega-traceless-full-trait-v1',
    'ordinary_trait':'same opposite null normal as d10ab264',
    'cartan_point':PT,'leading_scope':'selected literal torsion class omega, traceless 128 projection',
    'global_compact_joint_bidegrees_at_ghost_one':dims,
    'global_basis_profiles':profiles,
    'count_one':{'columns':len(B0),'exact_rank':rank0,'full_affine_kernel_dimension':len(K)},
    'count_three':{'columns_including_count_one_freedom':len(B1)+len(K),'exact_rank':rank1},
    'c0_coefficients':[str(v) for v in c0],'c1_coefficients':[str(v) for v in c1],
    'literal_c0_q0_identity':True,'literal_c1_q1_identity':True,
    'constant_primitive_support':len(q),'constant_primitive_evaluation_sha256':A.digest(q),
    'd0_q_equals_R_omega_traceless':True,'D_q_equals_M_omega_traceless':True,
    'complete_regular_trait_class_zero':True,
 }


def main():
 with redirect_stdout(StringIO()):
  C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
 R=C['tensor'](C['Counter'](C['U']),C['Counter'](C['V']))
 for count,v in dims.items():
  vals=[C['mult'](C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),R),
                  (1,1,1,1)) for r in range(2)]
  assert tuple(vals)==v
 with TemporaryDirectory(prefix='p05-full-trait-') as tmp:
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++'); assert cc
  exe=str(Path(tmp)/'kernel')
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':
 main()
