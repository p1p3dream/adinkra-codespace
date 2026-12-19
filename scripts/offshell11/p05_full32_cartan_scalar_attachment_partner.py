#!/usr/bin/env python3
"""Bind the scalar attachment and test its literal leading spinor partner."""
import subprocess,array,math,json,shutil,runpy
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_lorentz_scalar_parameter_order_two as A
import p05_full32_cartan_changed_vector_complex as AT
import p05_full32_cartan_rotation_gauge_second_order as K2
Q=A.Q;L=A.L;B=A.B;cl=A.cl;ct=A.ct;PT=A.PT
P=65521
profiles=[]
SIG_SHA="c7e743bd44708578dd3264fa3e1aba5cfc0894f157f4a8f2a5310ed5bc0012b2"
def bind():
 rec=A.read('lorentz_scalar_parameter_order_two',SIG_SHA)
 sig={(r,u,tuple(m)):F(c) for (r,u,m),c in rec['evaluated_sigma']}
 ar=json.loads(ct.ARCHIVE.read_bytes())
 U=[L.spec(2,{(r,u,tuple(m)):F(x) for r,u,m,x in row}) for row in ar['gauge_evaluation_basis']]
 u=L.lin(map(F,rec['first_order_coefficients']),U)
 assert A.digest(u)==rec['first_order_correction_evaluation_sha256']
 assert not A.d(sig) and A.d(u)==L.lin([-1],[A.n5(sig)])
 om=A.n5(u)
 assert om and not A.d(om) and not A.n5(om)
 m=rec['second_order_augmented_minor']
 assert all(om.get((r,u,tuple(m0)),0)==F(x[-1]) for (r,u,m0),x in zip(m['rows'],m['matrix']))
 return sig,u,om,rec
def radical(x):
 out=defaultdict(F)
 h=cl.pc.metric_signs()
 for (r,u,m),v in x.items():
  for i in range(16):
   if i not in m:
    q=(i,)+m
    out[r,u,tuple(sorted(q)),15-i]+=v*h[i]*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
def D(x):
 groups=defaultdict(dict)
 for (r,u,m,e),v in x.items():groups[e][r,u,m]=v
 return {(*k,e):v for e,y in groups.items() for k,v in A.d(y).items()}
def panel(r,groups,w,expected,exe):
 j=2;n=12+r;a=j-r
 W=cl.gram.W
 wt=tuple(a*x+r*y for x,y in zip(W[24][1:],W[0][1:]))
 bs=[(r,u,m,e) for e in range(16) for u in range(256) if u.bit_count()%2==(3-n)%2
     for m in cl.radical_masks(n).get(tuple(x+y-z for x,y,z in zip(wt,w[u],W[e][1:])),())]
 rows=defaultdict(lambda:defaultdict(int))
 for si,(rad,spin,aa,rr) in enumerate(groups[0 if r==1 else (2 if r else 1)]):
  k=2*(a*aa+r*rr)
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,rad).items())
  for i,(_,u,m,e) in enumerate(bs):
   for v,c in spin[u].items():rows[si,v,m,e][i]+=int(c)
   for q,c in ext(m):rows[si,u,q,e][i]+=2*c
   for t,c in rad[e].items():rows[si,u,m,t][i]+=2*c
   if k:rows[si,u,m,e][i]+=k
 rows=[v for x in rows.values() if (v:=B.clean(x))]
 profiles.append((r,len(bs),len(rows),expected))
 def local(prime):
  buf=array.array('i',[prime,len(bs),len(rows)])
  for v in sorted(rows,key=len):
   buf.append(len(v))
   for i,c in sorted(v.items()):buf.extend((i,c%prime))
  dat=subprocess.run([exe,str(expected)],input=buf.tobytes(),capture_output=True,check=True)
  aa=array.array('i');aa.frombytes(dat.stdout)
  assert aa[0]==expected
  c=1+expected;ans=[]
  for i in range(expected):
   num=aa[c]
   ans.append({aa[k]:aa[k+1] for k in range(c+1,c+2*num,2)})
   c+=1+2*num
  assert c==len(aa)
  return list(aa[1:1+expected]),ans
 def recover(v,M):
  a,b=M,v;s,t=0,1;lim=math.isqrt(M//2)
  while b>lim:
   q=a//b;a,b=b,a-q*b;s,t=t,s-q*t
  if not t or abs(t)>lim:raise ValueError(v)
  return F(b,t)
 free,aa=local(P); M=P
 for prime in (65537,65497,None):
  ans=[]
  try:
   for j,x in enumerate(aa):
    vals={i:recover(v,M) for i,v in x.items()}
    den=math.lcm(*(v.denominator for v in vals.values()))
    iv={k:int(v*den) for k,v in vals.items()}
    if not all(not sum(c*iv.get(i,0) for i,c in row.items()) for row in rows):
     raise ValueError('false reconstruction')
    assert all(vals.get(i,0)==(k==j) for k,i in enumerate(free))
    ans.append({bs[i]:v for i,v in vals.items()})
   break
  except ValueError:
   if prime is None:raise
   f,bb=local(prime)
   assert f==free
   mul=pow(M,-1,prime)
   aa=[{i:a0.get(i,0)+M*((b0.get(i,0)-a0.get(i,0))*mul%prime) for i in a0.keys()|b0.keys()}
       for a0,b0 in zip(aa,bb)]
   M*=prime
 return ans

def solve(exe):
 sig,u,w,rec=bind()
 previous=A.read('count5_cohomology',A.FIVE_SHA)
 assert previous['H3_dimension']==1 and F(rec['coefficient_in_sealed_count_five_nonboundary_line'])
 x=radical(w)
 assert x and not D(x)
 with redirect_stdout(StringIO()):
  T=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
 def mult(j,r):
  q=min(r,j-r)
  C=T['tensor'](T['tensor'](T['spin'],T['power'](T['U'],4-r,True)),T['Counter'](T['U']))
  return sum((-1)**i*T['mult'](T['tensor'](C,T['symV'](q-i)),
                  tuple(j+2*(k<i) for k in range(4))) for i in range(q+1))
 dims=[[mult(j,r) for r in range(j+1)] for j in (1,2,3)]
 assert dims==[[18,14],[31,40,12],[23,39,19,2]]
 gs=B.compact_lie()
 tangent=[B.stabilizer(gs,p) for p in (PT,PT[1:],PT[:1])]
 assert [r for r,k in tangent]==[16,11,11]
 groups=[B.stabilizer_actions(gs,k) for r,k in tangent]
 _,we,*_=cl.pc.active_data()
 C=[z for r,n in enumerate(dims[1]) for z in panel(r,groups,we,n,exe)]
 Y=[D(z) for z in C]
 rows=B.matrix(Y)
 aug=B.matrix([*Y,x])
 r=B.rank(rows,len(Y));ra=B.rank(aug,len(Y)+1)
 assert (r,ra)==(55,56)
 selected=K2.pivot_rows(aug)
 assert B.rank(selected,84)==56
 return {
     "schema":"p05-full32-cartan-scalar-attachment-partner-v1",
     "scalar_order_two_sha256":SIG_SHA,
     "sealed_count_five_scalar_sha256":A.FIVE_SHA,
     "literal_omega_coefficient_in_count_five_line":rec['coefficient_in_sealed_count_five_nonboundary_line'],
     "verified_Cartan_coefficients":{"d0_sigma":0,"d0_u_plus_D_sigma":0,
          "D_u_equals_omega":True,"d0_omega":0,"D_omega":0},
     "coefficient_lift_projectors":AT.projectors(),
     "attachment_chain_identities":AT.chain_identities(),
     "spinor_partner":{"radical_count":4,"ghost":3,"closed_literal_support":len(x),
              "bidegrees_ghost_one_two_three":dims,"stabilizer_profiles":profiles,
              "degree_two_rank":r,"degree_two_with_literal_rank":ra,
              "exact_augmented_minor":B.rank_minor(selected,84,56)},
     "scope":"One scalar attachment and leading spinor partner on the pinned trait; full-trait length of the partner not tested."
 }


def main():
 with TemporaryDirectory(prefix='p05-scalar-partner-') as tmp:
  source=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  exe=str(Path(tmp)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(source),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':main()
