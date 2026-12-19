#!/usr/bin/env python3
"""Scalar spinor length and the two literal antisymmetric second radical classes."""
import array
import json
import math
import runpy
import shutil
import subprocess
import sys
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import lru_cache
from io import StringIO
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import p05_full32_cartan_scalar_attachment_partner as Q

A,B,L,cl,PT=Q.A,Q.B,Q.L,Q.cl,Q.PT
P=65521
h=cl.pc.metric_signs()
pairs=list(combinations(range(16),2))
W=[x[1:] for x in cl.gram.W[:16]]
pw=[tuple(a+b for a,b in zip(W[i],W[j])) for i,j in pairs]
lin=L.lin
SEALED='8deaa390bb5cb654633f2e8bb2381c79d52190f238c1ca9dcf192b056c890263'
with redirect_stdout(StringIO()):
 C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
U=C['Counter'](C['U'])
forms={s:C['power'](C['V'],k,True) for s,k in [(36,2),(84,3)]}
assert sum(forms.values(),C['Counter']())==C['power'](C['U'],2,True)

def note(*args):
 print(*args,file=sys.stderr,flush=True)

def dN(x):
 fam=defaultdict(dict)
 for (r,u,m,e),v in x.items():fam[e][r,u,m]=v
 return {(*k,e):v for e,y in fam.items() for k,v in A.n5(y).items()}

def R1(x):
 out=defaultdict(F)
 for (r,u,m),v in x.items():
  for i,j in enumerate(m):
   out[r,u,m[:i]+m[i+1:],j]+=v*(-1)**(i+u.bit_count())
 return B.clean(out)

def R2(x):
 out=defaultdict(F)
 for (r,u,m),v in x.items():
  for e,(i,j) in enumerate(pairs):
   if i not in m and j not in m:
    # Metric-dual packaged antisymmetric pair. Factor convention is wedge, not twice wedge.
    z=(15-j,15-i)
    q=(i,j)+m
    assert z[0]<z[1]
    out[r,u,tuple(sorted(q)),pi[z]]-=v*h[i]*h[j]*cl.pc.sign(q)
 return B.clean(out)

pi={p:i for i,p in enumerate(pairs)}
def extcols(rad):
 return [{pi[k]:v for k,v in B.exterior(p,rad).items()} for p in pairs]

def dims(j,count,s):
 T=U if s==16 else forms[s]
 return [sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](min(j-r,r)-i)),
           tuple(j+2*(k<i) for k in range(4))) for i in range(min(j-r,r)+1))
         for r in range(min(j,count)+1)
         for rem in [C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),T)]]

def matprod(A,B):
 return [lin(x.values(),[A[i] for i in x]) for x in B]

def projectors(gs):
 # Trace dual on the 16-dimensional spinor. Use its nondegenerate matrix exactly.
 tr=[[sum(v*b.get((j,i),0) for (i,j),v in a.items()) for b in gs] for a in gs]
 coords=[{j:F(v) for j,v in enumerate(x) if v} for x in tr]
 inverse=[L.solve(coords,{k:F(1)}) for k in range(36)]
 act=[extcols([{i:v for (i,j),v in a.items() if j==u} for u in range(16)]) for a in gs]
 cas=[defaultdict(F) for _ in pairs]
 for i,x in enumerate(inverse):
  for j,c in enumerate(x):
   if c:
    for k,z in enumerate(matprod(act[i],act[j])):
     for l,v in z.items():cas[k][l]+=c*v
 cas=list(map(B.clean,cas))
 # The spinor trace form is 4 times the convention where vector weights have norm 1.
 # The normalizations are also fixed by the verified rank and quadratic identity.
 ev36,ev84=F(7,2),F(9,2)
 I=[{i:F(1)} for i in range(120)]
 z=[lin([1,-ev84],[a,b]) for a,b in zip(cas,I)]
 P36=[lin([1/(ev36-ev84)],[a]) for a in z]
 assert matprod(P36,P36)==P36
 assert sum(x.get(i,0) for i,x in enumerate(P36))==36
 assert all(matprod(P36,a)==matprod(a,P36) for a in act)
 P84=[lin([1,-1],[a,b]) for a,b in zip(I,P36)]
 return {36:P36,84:P84},[str(ev36),str(ev84)]

def on_spectator(M,x):
 out=defaultdict(F)
 for (r,u,m,e),v in x.items():
  for j,c in M[e].items():out[r,u,m,j]+=c*v
 return B.clean(out)

def reduced_spectator(s,projs,with_lift=False):
 # Choose independent projected monomials within each weight space.
 proj=projs[s]
 ww=defaultdict(list)
 for i,w in enumerate(pw):ww[w].append(i)
 old=[];recon={}
 for inds in ww.values():
  z=[];ii=[]
  for i in inds:
   if B.rank(B.matrix([*z,proj[i]]),len(z)+1)>len(z):
    ii.append(len(old));old.append(proj[i]);z.append(proj[i])
  for i in inds:
   c=L.solve(z,proj[i]) if proj[i] else []
   recon[i]={j:v for j,v in zip(ii,c) if v}
   assert lin(recon[i].values(),[old[j] for j in recon[i]])==proj[i]
 assert len(old)==s
 def action(rad):
  return matprod([recon[i] for i in range(120)],matprod(extcols(rad),old))
 out=([pw[next(iter(v))] for v in old],action,lambda x:on_spectator(recon,x))
 return (*out,lambda x:on_spectator(old,x)) if with_lift else out

def reconstruct(equations,basis,k,exe):
 rr=sorted(equations,key=len)
 def local(prime):
  buf=array.array('i',[prime,len(basis),len(rr)])
  for v in rr:
   buf.append(len(v))
   for i,c in sorted(v.items()):buf.extend((i,c%prime))
  a=array.array('i');a.frombytes(subprocess.run([exe,str(k)],input=buf.tobytes(),capture_output=True,check=True).stdout)
  assert a[0]==k,(len(basis),len(rr),k,a[0])
  f=list(a[1:1+k]);p=1+k;z=[]
  for i in range(k):
   n=a[p];z.append({a[q]:a[q+1] for q in range(p+1,p+1+2*n,2)});p+=1+2*n
  assert p==len(a)
  return f,z
 def lift(v,mod):
  a,b=mod,v;s,t=0,1;lim=math.isqrt(mod//2)
  while b>lim:
   q=a//b;a,b=b,a-q*b;s,t=t,s-q*t
  if not t or abs(t)>lim:raise ValueError
  return F(b,t)
 free,x=local(P);mod=P
 for p in (65537,65497,65479,None):
  try:
   ans=[]
   for i,v in enumerate(x):
    q={j:lift(c,mod) for j,c in v.items()}
    dd=math.lcm(*(v.denominator for v in q.values()))
    ints={j:int(v*dd) for j,v in q.items()}
    if any(sum(v*ints.get(j,0) for j,v in y.items()) for y in rr):raise ValueError
    assert [q.get(j,0) for j in free]==[int(i==f) for f in range(k)]
    ans.append({basis[j]:v for j,v in q.items() if v})
   return ans
  except ValueError:
   if p is None:raise
   f,z=local(p);assert f==free
   u=pow(mod,-1,p)
   x=[{i:a.get(i,0)+mod*((b.get(i,0)-a.get(i,0))*u%p) for i in a.keys()|b.keys()} for a,b in zip(x,z)]
   mod*=p

def panel(j,r,count,w,groups,k,exe,spinor=False):
 n=16-count+r;a=j-r
 _,aw,*_=cl.pc.active_data()
 wt=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 ex=cl.radical_masks(n)
 bs=[(r,u,m,e) for e,ew in enumerate(w) for u in range(256) if u.bit_count()%2==(j+spinor-n)%2
     for m in ex.get(tuple(x+y-z for x,y,z in zip(wt,aw[u],ew)),())]
 rows=defaultdict(lambda:defaultdict(int))
 for g,(rad,spin,aa,rr,acts) in enumerate(groups[0 if r and a else (2 if r else 1)]):
  scale=math.lcm(*(F(v).denominator for b in acts for v in b.values()))
  ea=[{i:int(2*scale*c) for i,c in b.items()} for b in acts]
  cf=2*(a*aa+r*rr)*scale
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,rad).items())
  for i,(_,u,m,e) in enumerate(bs):
   for v,c in spin[u].items():rows[g,v,m,e][i]+=int(c)*scale
   for q,c in ext(m):rows[g,u,q,e][i]+=2*c*scale
   for t,c in ea[e].items():rows[g,u,m,t][i]+=c
   if cf:rows[g,u,m,e][i]+=cf
 rows=[q for y in rows.values() if (q:=B.clean(y))]
 note('panel',len(w),j,r,len(bs),len(rows),k)
 return reconstruct(rows,bs,k,exe),[j,r,len(bs),len(rows),k]

def groups(gs,action):
 ts=[B.stabilizer(gs,p) for p in (PT,PT[1:],PT[:1])]
 assert [r for r,_ in ts]==[16,11,11]
 return [[(rad,spin,aa,rr,action(rad)) for rad,spin,aa,rr in B.stabilizer_actions(gs,k)] for _,k in ts]

def length(exe,gs,sig,u,om):
 old=A.read('scalar_attachment_partner',SEALED)
 assert old['spinor_partner']['degree_two_with_literal_rank']==56
 assert old['spinor_partner']['closed_literal_support']==len(Q.radical(om))
 g=groups(gs,lambda z:z)
 rz=Q.radical(sig)
 assert rz and not Q.D(rz)
 C1=[];prof=[]
 for r,k in enumerate(dims(1,0,16)):
  z,q=panel(1,r,0,W,g,k,exe,spinor=True);C1+=z;prof.append(q)
 X=[Q.D(x) for x in C1]
 c=L.solve(X,rz)
 a=lin(c,C1)
 assert Q.D(a)==rz
 p0=lin([1,-1,-1],[dN(a),Q.radical(u),R1(sig)])
 p1=lin([-1],[R1(u)])
 ro,mo=Q.radical(om),R1(om)
 assert not Q.D(p0)
 assert lin([1,1],[dN(p0),Q.D(p1)])==ro
 assert dN(p1)==mo
 note('spinor length pass',len(p0),len(p1))
 return {'bidegree_profiles':prof,'cleanup_coefficients':list(map(str,c)),
        'a_sha256':A.digest(a),'primitive_support':[len(p0),len(p1)],
        'primitive_sha256':[A.digest(p0),A.digest(p1)],
        'verified_coefficients':[0,1,2],'annihilator':'(delta)'}

def modQ(x):return F(x).numerator*pow(F(x).denominator,-1,P)%P

def modpiv(rows):
 piv={};picked=[]
 for k,row in sorted(rows.items(),key=lambda x:(len(x[1]),x[0])):
  z={j:modQ(v) for j,v in row.items() if modQ(v)}
  while z:
   j=min(z);v=z[j]
   if j not in piv:
    t=pow(v,-1,P);piv[j]={i:c*t%P for i,c in z.items()};picked.append((k,j,v))
    break
   for i,c in piv[j].items():
    b=(z.get(i,0)-v*c)%P
    if b:z[i]=b
    else:z.pop(i,None)
 return picked

def minor(rows,picked):
 rr=[r for r,c,v in picked];cc=[c for r,c,v in picked]
 return {'prime':P,'rows':rr,'columns':cc,'determinant_mod_prime':math.prod(v for r,c,v in picked)%P,
         'matrix_mod_prime':[[modQ(rows[r].get(c,0)) for c in cc] for r in rr]}

def second(exe,gs,projs,typ,target):
 w,act,down=reduced_spectator(typ,projs)
 g=groups(gs,act)
 Z=down(target);assert Z and not Q.D(Z)
 profiles=[];C2=[]
 for r,k in enumerate(dims(2,3,typ)):
  z,q=panel(2,r,3,w,g,k,exe);C2+=z;profiles.append(q)
 Y=[Q.D(x) for x in C2]
 rows=B.matrix([*Y,Z])
 picks=modpiv(rows)
 use=[j for _,j,_ in picks if j<len(Y)]
 N=len(Y)
 note('second ranks',typ,N,len(use),len(picks),len(Z))
 out={'type':typ,'literal_support':len(Z),'literal_sha256':A.digest(Z),
    'bidegree_profiles':profiles,'modular_rank':len(use),'modular_augmented_rank':len(picks)}
 if len(use)==len(picks):
  ks=[r for r,j,v in picks]
  co=L.solve([Y[j] for j in use],Z,ks)
  v=lin(co,[C2[j] for j in use])
  assert Q.D(v)==Z
  out.update({'boundary':True,'source_columns':use,'primitive_coefficients':list(map(str,co)),
       'primitive_support':len(v),'primitive_sha256':A.digest(v)})
 else:
  C1=[]
  for r,k in enumerate(dims(1,3,typ)):
   z,q=panel(1,r,3,w,g,k,exe);C1+=z;profiles.append(q)
  X=B.matrix([Q.D(x) for x in C1])
  xpick=modpiv(X)
  assert N-len(xpick)==len(use)
  out.update({'boundary':False,'characteristic_zero_boundary_rank':len(use),
              'degree_one_minor':minor(X,xpick),'augmented_minor':minor(rows,picks)})
 return out

def main():
 import argparse
 ap=argparse.ArgumentParser()
 ap.add_argument('--part',choices=('length','36','84'),required=True)
 arg=ap.parse_args()
 sig,u,om,_=Q.bind()
 gs=B.compact_lie()
 with TemporaryDirectory(prefix='p05-cartanscalar2-') as tmp:
  exe=str(Path(tmp)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  if arg.part=='length':out=length(exe,gs,sig,u,om)
  else:
   pj,eigs=projectors(gs)
   out=second(exe,gs,pj,int(arg.part),R2(om))
   out['casimir_eigenvalues_in_spinor_trace_normalization']=eigs
 print(json.dumps(out,indent=2))

if __name__=='__main__':main()
