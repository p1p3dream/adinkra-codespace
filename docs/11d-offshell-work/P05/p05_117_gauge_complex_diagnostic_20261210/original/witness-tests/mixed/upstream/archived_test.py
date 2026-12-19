#!/usr/bin/env python3
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import gzip,json
import p05_full32_cartan_85_correction_screen as S
E,C,L,cl,B=S.E,S.C,S.L,S.cl,S.B
G={ (a,b):(vals,terms) for a,b,vals,terms,_ in E.matrix()[0] }
P=Path(__file__).resolve().parent
Z0=P.parent/'D_eta-single117-equation.json.gz'
assert sha256(Z0.read_bytes()).hexdigest()=='8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796'
Z={(o,r,u,sum(1<<i for i in m)):Q(n,d) for o,r,u,m,n,d in json.loads(gzip.decompress(Z0.read_bytes()))['entries']}
p,full,tang=S.tangent()
N=range(9)
du={};dire={};comp={}
def key(z):return tuple(sorted(z.items()))
for a in N:
 for k in (0,1):
  mat={(i,j):-x for o,i,j,x in G[a,9][0] if o==k}
  assert {int(i<16)-int(j<16) for i,j in mat}=={1-2*k}
  dire[a,k]=S.act_vec(mat,p)
  du[a,k]=mat
  co=tang.read(dire[a,k])
  assert S.act_vec(S.combine(full,co),p)==dire[a,k]
  comp[a,k]=key(co)
def put(z,k,v):
 x=z.get(k,0)+v
 if x:z[k]=x
 elif k in z:del z[k]
def suminto(z,b,v):
 for k,x in v.items():put(z,k,b*x)
@lru_cache(None)
def theta_comp(co):
 M=S.combine(L.gs,{i:x for i,x in co if i<36})
 c=[{} for _ in range(16)]
 for (i,j),x in M.items():c[j][i]=x
 sp=[{} for _ in range(256)]
 for u in range(256):
  for v,x in cl.pc.spinlift(c,u).items():sp[v][u]=x
 return sp,cl.pc.transpose(c)
@lru_cache(20000)
def th(co,r,u,m):
 if not 0<=r<=4:return {}
 sp,ext=theta_comp(co)
 z={(u0,m):v for u0,v in sp[u].items()}
 for k,v in B.exterior(C.mask_word(m),ext).items():put(z,(u,sum(1<<i for i in k)),v)
 w=dict(co)
 put(z,(u,m),(4-r)*w.get(36,0)+r*w.get(37,0))
 return z
@lru_cache(10000)
def right(a,u,m):
 z={}
 for (q,i,j),x in G[a,9][1].items():
  for s,v,y,b in E.r_pre(i,u,m):
   for w,vv,yy,c in E.r_pre(j,v,y):
    put(z,(q+s+w,vv,yy),x*b*c)
 return z
def tr_th(c,source_r,t):
 o,r,u,m=t
 return {(o,source_r,v,n):x for (v,n),x in th(c,source_r,u,m).items()}
def pl(u,v):return {**u,**v} # unused
def composer(row,callback):
 z={}
 for k,x in row.items():suminto(z,x,callback(k))
 return z
def top(a,j,k):return j+a-2*k
@lru_cache(20000)
def single(a,t):
 o,r,u,m=t;M={}
 for i in (0,1):
  suminto(M,1,tr_th(comp[a,i],r+1-2*i,(o-i,r,u,m)))
 for (s,v,n),x in right(a,u,m).items():put(M,(o-s,r,v,n),x)
 return M
def mul(A,B):
 Bl=defaultdict(list);out={}
 for (i,j),v in B.items():Bl[i].append((j,v))
 for (i,j),v in A.items():
  for k,w in Bl[j]:put(out,(i,k),v*w)
 return out
def bracket(A,B):
 z=mul(A,B);suminto(z,-1,mul(B,A));return z
# Label A_C is minus the compact compensator's vector-field matrix.
# A homogeneous noncompact direction has the same expansion in both orders.
@lru_cache(None)
def expand_bracket(co,b):
 Lc=S.combine(full,{i:x for i,x in co if i<36})
 coeff={}
 for j in (0,1):
  q=bracket(du[b,j],Lc);U={}
  for a in N:
   g=du[a,j]
   U[a]=sum(x*q.get(k,0) for k,x in g.items())/sum(x*x for x in g.values())
  assert S.combine([du[a,j] for a in N],U)==q
  if j==0:coeff=U
  else:assert coeff==U
 return tuple((a,x) for a,x in coeff.items() if x)
# First route: move the compact generator through the actual descendant M_b z.
# M_C z=0 on the compact scalar seed, so the surviving orbit term is [M_C,M_b]z.
def routed(a,b,t):
 o,r,u,m=t;straight={};orbit={}
 for i in (0,1):
  R=r+1-2*i;site=(o-i,R,u,m)
  if not 0<=R<=4:continue
  suminto(straight,1,composer(tr_th(comp[a,i],R,site),lambda y: single(b,y)))
  for aa,x in expand_bracket(comp[a,i],b):suminto(orbit,x,single(aa,site))
 for (s,v,n),x in right(a,u,m).items():
  suminto(straight,x,single(b,(o-s,r,v,n)))
 return straight,orbit
# Independent route: evaluate the signed mixed Hessian on the original scalar
# with the defining linear vector fields, not with any Lie commutator on Wz.
@lru_cache(None)
def tail(a,i,b,j):
 v=dire[a,i];Lcomp=S.combine(full,dict(comp[b,j]))
 h=S.act_vec(du[b,j],v);suminto(h,-1,S.act_vec(Lcomp,v))
 c=tang.read(h)
 assert S.act_vec(S.combine(full,c),p)==h
 return key(c)
def direct(a,b,t):
 o,r,u,m=t;d={}
 for i in (0,1):
  for j in (0,1):
   src=r+2-2*i-2*j;site=(o-i-j,src,u,m)
   ans=tr_th(tail(a,i,b,j),src,site)
   suminto(ans,1,composer(tr_th(comp[b,j],src,site),lambda y:tr_th(comp[a,i],src,y)))
   suminto(d,1,ans)
 for i in (0,1):
  src=r+1-2*i
  for (j,v,n),x in right(b,u,m).items():suminto(d,x,tr_th(comp[a,i],src,(o-i-j,src,v,n)))
  for (j,v,n),x in right(a,u,m).items():suminto(d,x,tr_th(comp[b,i],src,(o-i-j,src,v,n)))
 for (i,v,n),x in right(a,u,m).items():
  for (j,vv,nn),y in right(b,v,n).items():put(d,(o-i-j,r,vv,nn),x*y)
 return d
def calc(st):return sum(x*Z[k] for k,x in st.items() if k in Z)
def readrow(z):return [([o,r,u,m],str(v)) for (o,r,u,m),v in sorted(z.items())]
def sdict(t):return [[i,str(x)] for i,x in t]
def script():
 # Prefer a shortest word on the two root directions, with nonzero orbit
 # contribution. Include a row that needs a nonzero Euler correction.
 from random import Random
 tests=[];progress=0;orbit_nonzero=0;total_nonzero=0
 rng=Random(210); seed_sites=list(Z); rng.shuffle(seed_sites)
 for a,b in [(7,7),(7,8),(7,0),(8,0),(0,7)]+[(i,j) for i in N for j in N]:
  bb=[expand_bracket(comp[a,i],b) for i in (0,1)]
  if not any(bb):continue
  # Choose deterministic lexicographic rows starting from a known native pivot.
  pivot=(1,0,191,sum(1<<j for j in (0,1,2,3,4,8,9,10,12,13,15)))
  sites=[pivot]+[(o+1,r,u,m) for o,r,u,m in seed_sites[:124]]
  for t in sites:
   s,c=routed(a,b,t);h=direct(a,b,t)
   x,y,z=calc(s),calc(c),calc(h);progress+=1
   orbit_nonzero+=bool(y);total_nonzero+=bool(z)
   if x+y!=z:
    print('FAIL',a,b,t,'routed',x,'orbit',y,'direct',z,'rows',len(s),len(c),len(h),flush=True)
    print('stencil difference length',len(set(s)|set(c)|set(h)))
    return 1
   if y and z:
    out=dict(seed_sha=sha256(Z0.read_bytes()).hexdigest(),matrix_ids=[[a,9],[b,9]],
      output=t,straight=readrow(s),compact_orbit=readrow(c),direct_hessian=readrow(h),
      straight_value=str(x),compact_orbit_value=str(y),literal_value=str(z),
      compact_brackets=[sdict(v) for v in bb],tested_rows=progress,
      matches=[sdict(comp[a,i]) for i in (0,1)],
      inner_matches=[sdict(comp[b,i]) for i in (0,1)],
      second_derivative_matches=[[i,j,sdict(tail(a,i,b,j))] for i in (0,1) for j in (0,1)])
    dest=P/'descendant-control.json'
    dest.write_text(json.dumps(out,indent=2)+'\n')
    print('PASS',a,b,t,'mod65521',*[v.numerator*pow(v.denominator,-1,65521)%65521 for v in (x,y,z)],
     'rows',len(s),len(c),len(h),'pricereads',progress,'sha',sha256(dest.read_bytes()).hexdigest(),flush=True)
    return 0
 print('no nonzero found',progress,orbit_nonzero,total_nonzero,flush=True)
 return 2
if __name__=='__main__':raise SystemExit(script())
