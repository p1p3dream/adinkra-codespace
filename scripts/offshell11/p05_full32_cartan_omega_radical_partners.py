#!/usr/bin/env python3
"""Literal radical-partner screen for the changed vector Cartan attachment."""
import argparse,json,array,math,subprocess,shutil,runpy
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_changed_vector_complex as A
S=A.S;L=A.L;N=A.N;B=A.B;cl=B.cl;ct=B.ct;PT=ct.POINT
labels=list((e,i) for e in range(9) for i in range(16))
weights={t:tuple(a+b for a,b in zip(N.vw[t[0]],cl.gram.W[t[1]][1:])) for t in labels}
simple=[{(i,j):c for j,col in enumerate(cols) for i,c in col.items()} for cols in cl.pc.label_maps()[:8]]
def matrix(M):
 U=[{i:c for (i,j),c in M.items() if j==u and c} for u in range(16)]
 V=N.dual(M)
 return {(e,i):{**{(f,i):c for f,c in V[e].items() if f!=e},
               **{(e,j):c for j,c in U[i].items() if i!=j},
               **({(e,i):V[e].get(e,0)+U[i].get(i,0)} if V[e].get(e,0)+U[i].get(i,0) else {})}
          for e,i in labels}
Cs=[matrix(M) for M in simple]
def act(v,M):
 o=defaultdict(F)
 for h,c in v.items():
  for g,s in M[h].items():o[g]+=c*s
 return B.clean(o)
def highest(w):
 labs=[q for q in labels if weights[q]==w]
 rows=defaultdict(dict)
 for n,q in enumerate(labs):
  for j,C in enumerate(Cs[:4]):
   for t,c in C[q].items(): rows[j,t][n]=c
 rk,vs=cl.exact_kernel(rows,len(labs))
 assert len(vs)==1
 return {q:F(c) for q,c in zip(labs,vs[0]) if c}
def gen(w,dim):
 ini=highest(w)
 bank=[ini];pool={w:[ini]}
 for v in bank:
  for C in Cs[4:]:
   z=act(v,C)
   if not z:continue
   ww={weights[x] for x in z};u,=ww
   old=pool.setdefault(u,[])
   if B.rank(B.matrix([*old,z]),len(old)+1)>len(old):
    old.append(z);bank.append(z)
 assert len(bank)==dim
 return bank
low=gen((1,1,1,1),16); high=gen((3,1,1,1),128)
bases=[*low,*high]; wfull=[weights[next(iter(v))] for v in bases]
Wgroups={w:[] for w in weights.values()}
for i,w in enumerate(wfull):Wgroups[w].append(i)
bylabel={}
for t in labels:
 cols=Wgroups[weights[t]]
 cf=L.solve([bases[i] for i in cols],{t:F(1)})
 bylabel[t]={i:c for i,c in zip(cols,cf) if c}
 assert L.lin(cf,[bases[i] for i in cols])=={t:F(1)}
def down(x):
 ans=defaultdict(F)
 for t,c in x.items():
  for i,v in bylabel[t].items():ans[i]+=c*v
 return B.clean(ans)
trans={}
def spec_mat(G):
 key=tuple(sorted((k,v) for k,v in G.items() if v))
 if key not in trans:
  M=matrix(dict(key))
  res=[down(act(x,M)) for x in bases]
  assert all((i<16)==(j<16) for j,y in enumerate(res) for i in y)
  trans[key]=res
 return trans[key]
def literal():
 rec=A.read('rotation_gauge_second_order',A.SECOND)
 U=[v for r,q in enumerate((20,25,8)) for v in N.panel(2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
 u=L.lin(map(F,rec['first_order']['particular_coefficients']),U)
 assert A.digest(u)==rec['first_order']['particular_evaluation_sha256']
 om=S.normal(u)
 changed=A.read('changed_vector_complex','35024ddbb971b4a953bb56a0772e3035d89e7a91a73c31f4a0b9a1bf6c95b473')
 assert A.digest(om)==changed['evaluation_sha256']['omega']
 out=defaultdict(F)
 h=cl.pc.metric_signs()
 for (r,v,m,e),x in om.items():
  for i in range(16):
   if i in m:continue
   q=(i,)+m
   c=x*h[i]*cl.pc.sign(q)*(-1)**v.bit_count()
   for j,f in bylabel[e,15-i].items():
    out[r,v,tuple(sorted(q)),j]+=c*f
 z=B.clean(out)
 assert not L.d(z,PT)  # L.d treats arbitrary spectator indices as neutral.
 return [{k:v for k,v in z.items() if low<=k[-1]<hi} for low,hi in ((0,16),(16,144))]
def tg_matrix(ker):
 out=[]
 for c,a in zip(ker,B.stabilizer_actions(L.gs,ker)):
  M=defaultdict(int)
  for n,G in zip(c,L.gs):
   for k,v in G.items():M[k]+=n*v
  out.append((*a,spec_mat(M)))
 return out
groups=[tg_matrix(B.stabilizer(L.gs,p)[1]) for p in (PT,PT[1:],PT[:1])]
P=65521
DIMS={0:{1:(23,18),2:(41,59,21)},1:{1:(57,43),2:(112,150,50)}}
def weight_coord(j,r,lo,hi):
 A=j-r;n=11+r
 w=tuple(A*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 ex=cl.radical_masks(n)
 return [(r,u,m,e) for e in range(lo,hi) for u in range(256) if u.bit_count()%2==(j+1-n)%2
          for m in ex.get(tuple(a+b-c for a,b,c in zip(w,L.weights[u],wfull[e])),())]
def panel(j,r,typ,exe,profiles):
 lo,hi=(0,16) if typ==0 else (16,144)
 basis=weight_coord(j,r,lo,hi)
 gr=groups[0 if r and j-r else (r and 2 or 1)]
 rows=defaultdict(lambda:defaultdict(int))
 @lru_cache(None)
 def extra(k,m): return tuple(B.exterior(m,gr[k][0]).items())
 for si,(rad,spin,sa,sr,ext) in enumerate(gr):
  s=math.lcm(*(c.denominator for z in ext[lo:hi] for c in z.values()))
  k=2*((j-r)*sa+r*sr)*s
  extloc=[{e:int(2*s*c) for e,c in z.items()} for z in ext]
  for idx,(_,u,m,e) in enumerate(basis):
   for v,c in spin[u].items():rows[si,v,m,e][idx]+=s*int(c)
   for q,c in extra(si,m):rows[si,u,q,e][idx]+=2*s*c
   for q,c in extloc[e].items():rows[si,u,m,q][idx]+=c
   if k:rows[si,u,m,e][idx]+=k
 rows=[w for z in rows.values() if (w:=B.clean(z))]
 buf=array.array('i',[P,len(basis),len(rows)])
 for z in sorted(rows,key=len):
  buf.append(len(z))
  for i,c in sorted(z.items()):buf.extend((i,c%P))
 profiles.append([j,r,len(basis),len(rows),DIMS[typ][j][r]])
 del rows
 dat=subprocess.run([exe],input=buf.tobytes(),check=True,capture_output=True)
 a=array.array('i');a.frombytes(dat.stdout)
 n=a[0]; assert n==DIMS[typ][j][r],(typ,j,r,n,DIMS[typ][j])
 return a,basis
@lru_cache(None)
def reduce(k):
 r,u,m,e=k
 # Sketch rows are integer sums of coordinate evaluations with a fixed signed hash.
 x=hash(k)
 return x%1024,1-2*((x>>10)&1)
def add(out,k,v):
 h,s=reduce(k);out[h]=(out.get(h,0)+s*v)%P
def sketch(A,BS):
 n=A[0]; j=1+n
 cols=[]
 for idx in range(n):
  z=A[j]; out={}
  for i in range(j+1,j+2*z,2):
   r,u,m,e=BS[A[i]];c=A[i+1]
   for v,b in cl.pc.g(8,u).items():add(out,(r,v,m,e),b*c)
   if 0 not in m:add(out,(r+1,u,(0,)+m,e),(-1)**u.bit_count()*c)
  cols.append(out);j+=1+2*z
 assert j==len(A)
 return cols

def residue(x):
 x=F(x)
 return x.numerator*pow(x.denominator,-1,P)%P


def witness(cols):
 rows=defaultdict(dict)
 for i,col in enumerate(cols):
  for j,c in col.items():
   if c:rows[j][i]=c
 piv={}; selected=[]
 for label,v in sorted(rows.items(),key=lambda t:(len(t[1]),t[0])):
  a=v.copy()
  while a:
   k=min(a);c=a[k]
   if k not in piv:
    inv=pow(c,-1,P)
    piv[k]={i:y*inv%P for i,y in a.items()}
    selected.append((label,k))
    break
   for i,b in piv[k].items():
    x=(a.get(i,0)-c*b)%P
    if x:a[i]=x
    else:a.pop(i,None)
 ix=[i for i,_ in selected]
 jx=[j for _,j in selected]
 matrix=[[rows[i].get(j,0) for j in jx] for i in ix]
 z=[row[:] for row in matrix]
 det=1
 for i in range(len(z)):
  k=next(k for k in range(i,len(z)) if z[k][i])
  if k!=i:
   z[i],z[k]=z[k],z[i]
   det=-det
  elem=z[i][i]
  det=det*elem%P
  inv=pow(elem,-1,P)
  for k in range(i+1,len(z)):
   if z[k][i]:
    v=z[k][i]*inv%P
    for j in range(i,len(z)):z[k][j]=(z[k][j]-v*z[i][j])%P
 assert det
 return {'rank':len(ix),'sketch_rows':ix,'columns':jx,'determinant_mod_prime':det,
         'minor_mod_prime':matrix}


def verify_counts(typ):
 with redirect_stdout(StringIO()):
  C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
 tx=C['tensor']; count=C['Counter']; U=count(C['U']); V=count(C['V'])
 ext=U if not typ else tx(U,V)-U
 assert sum(ext.values())==(16 if not typ else 128)
 for j in (1,2):
  dims=[]
  for r in range(j+1):
   m=min(r,j-r)
   z=tx(tx(C['spin'],C['power'](C['U'],5-r,True)),ext)
   dims.append(sum((-1)**i*C['mult'](tx(z,C['symV'](m-i)),
                    tuple(j+2*(k<i) for k in range(4))) for i in range(m+1)))
  assert tuple(dims)==DIMS[typ][j]


def main():
 p=argparse.ArgumentParser()
 p.add_argument('--type',type=int,choices=(16,128),default=16)
 k=p.parse_args().type
 typ=int(k==128)
 verify_counts(typ)
 Z=literal()[typ]
 assert Z and not L.d(Z,PT)
 with TemporaryDirectory(prefix='p05-cartan-partner-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  profiles=[]; Ws={}
  for j in (1,2):
   C=[]
   for r in range(j+1):C.extend(sketch(*panel(j,r,typ,exe,profiles)))
   if j==1:Ws['d1']=witness(C)
  zz={}
  for a,v in Z.items():add(zz,a,residue(v))
  Ws['d2_augmented']=witness([*C,zz])
  Ws['d2']=witness(C)
 dim2=sum(DIMS[typ][2])
 upper=dim2-Ws['d1']['rank']
 assert Ws['d2_augmented']['rank']>upper
 assert Ws['d2']['rank']==upper
 print(json.dumps({
  'schema':'p05-full32-cartan-omega-radical-partner-v1',
  'projection':k,'prime':P,'upstream_omega_digest':'from changed-vector receipt 35024ddb',
  'evaluation_point':PT,'literal_projected_cycle_support':len(Z),
  'projection_eval_sha256':sha256(json.dumps([(q,str(c)) for q,c in sorted(Z.items())]).encode()).hexdigest(),
  'stabilizer_profiles':profiles,'global_cochain_bidegrees':DIMS[typ],
  'characteristic_zero_d2_upper_bound':upper,'witnesses':Ws,
  'literal_projected_class_is_nonboundary':True
 },indent=2))


if __name__=='__main__':
 main()
