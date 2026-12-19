#!/usr/bin/env python3
"""Certify the second-order obstruction for the literal Cartan rotation gauge cycle."""
import json,runpy,subprocess,math,shutil
from hashlib import sha256
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import p05_full32_cartan_null_rotation_obstruction as N
L=N.L; B=N.B; cl=N.cl; ct=N.ct; PT=ct.POINT
FIRST=L.P05/'p05_full32_cartan_rotation_gauge_first_normal-20261203.json'
FIRST_SHA='d10ab264e15c3116f062d900b782253e9d4c7d9cdb339e2b9494edd0c2b8a818'
assert sha256(FIRST.read_bytes()).hexdigest()==FIRST_SHA
rec=json.loads(FIRST.read_bytes())
Z={(r,u,tuple(m),e):F(v) for r,u,m,e,v in rec['literal_z_rot_evaluation']}
assert not L.d(Z,PT)
ell={(i,j):F(values[6,],2) for (i,j,r),values in N.tbl.items() if r==1 and (6,) in values}
def normal(x):
 out=defaultdict(F)
 for (r,u,m,e),v in x.items():
  for i,c in PT:
   if i<16 and 15-i in m:
    j=15-i; idx=m.index(j)
    out[r+1,u,m[:idx]+m[idx+1:],e]-=v*c*ell[i,j]*(-1)**(idx+u.bit_count())
 return B.clean(out)
with redirect_stdout(StringIO()):
 C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
def mult(ghost,r,count):
 rem=C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),C['Counter'](C['V']))
 q=min(r,ghost-r)
 return sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](q-i)),tuple(ghost+2*(k<i) for k in range(4))) for i in range(q+1))
groups=[N.ext_acts(B.stabilizer(N.gs,p)[1]) for p in (PT,PT[1:],PT[:1])]
P=65521
def modQ(x):
 x=F(x)
 return x.numerator*pow(x.denominator,-1,P)%P
def pivot_rows(rows):
 piv={}; picked={}
 for k,row in sorted(rows.items(),key=lambda x:(len(x[1]),x[0])):
  v={i:modQ(c) for i,c in row.items() if modQ(c)}
  while v:
   i=min(v); c=v[i]
   if i not in piv:
    n=pow(c,-1,P)
    piv[i]={j:b*n%P for j,b in v.items()}
    picked[k]=row
    break
   for j,b in piv[i].items():
    s=(v.get(j,0)-c*b)%P
    if s:v[j]=s
    else:v.pop(j,None)
 return picked
def vmat(cols):
 rows={}
 for i,col in enumerate(cols):
  for k,v in col.items():
   rows.setdefault(k,{})[i]=v
 return rows
def fast_panel(r,count,DIM,exe,profiles):
 import array
 a=2-r; n=16-count+r
 ex=cl.radical_masks(n)
 w=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 basis=sorted({(u,m,e) for e in range(9) for u in range(256) if u.bit_count()%2==(2-n)%2
        for m in ex.get(tuple(x+y-z for x,y,z in zip(w,L.weights[u],N.vw[e])),())})
 cgroup=groups[0 if r==1 else (r and 2 or 1)]
 rows=defaultdict(lambda:defaultdict(int))
 from functools import lru_cache
 exterior=lru_cache(None)(lambda m,k:tuple(B.exterior(m,cgroup[k][0]).items()))
 for si,(rr,ss,sa,sr,ev) in enumerate(cgroup):
  k=2*(a*sa+r*sr)
  for l,(u,m,e) in enumerate(basis):
   for v,c in ss[u].items():rows[si,v,m,e][l]+=int(c)
   for q,z in exterior(m,si):rows[si,u,q,e][l]+=2*z
   for q,z in ev[e].items():rows[si,u,m,q][l]+=int(2*z)
   if k:rows[si,u,m,e][l]+=k
 rows=[v for z in rows.values() if (v:=B.clean(z))]
 profiles.append((count,r,len(basis),len(rows),DIM))
 packed=sorted(rows,key=len)
 def modbasis(prime):
  buf=array.array('i',[prime,len(basis),len(rows)])
  for z in packed:
   buf.append(len(z))
   for i,c in sorted(z.items()):buf.extend((i,c%prime))
  data=subprocess.run([exe],input=buf.tobytes(),capture_output=True,check=True)
  a=array.array('i'); a.frombytes(data.stdout)
  assert a.itemsize==4
  k=a[0]; frees=tuple(a[1:1+k]); assert k==DIM,(k,DIM,count,r)
  i=1+k; out=[]
  for f in frees:
   num=a[i]
   vals={a[j]:a[j+1] for j in range(i+1,i+2*num,2)}
   out.append(vals)
   i+=1+2*num
  assert i==len(a)
  return frees,out
 def reconstruct(v,mod):
  lim=math.isqrt(mod//2)
  u,w=mod,v; a,b=0,1
  while w>lim:
   q=u//w
   u,w=w,u-q*w; a,b=b,a-q*b
  if not b or abs(b)>lim or (w-v*b)%mod: raise ValueError((v,mod))
  return F(w,b)
 M=P
 frees,res=modbasis(P)
 for pp in (65537,65497,65479,None):
  ans=[]
  try:
   for f,z in zip(frees,res):
    vals={k:reconstruct(v,M) for k,v in z.items()}
    h=math.lcm(*(v.denominator for v in vals.values()))
    iv={k:int(v*h) for k,v in vals.items()}
    assert iv[f]==h
    if not all(not sum(c*iv.get(j,0) for j,c in row.items()) for row in rows):
     raise ValueError('false rational reconstruction')
    assert all(iv.get(q,0)==(h if q==f else 0) for q in frees)
    ans.append({(r,*basis[k]):v for k,v in vals.items()})
   break
  except ValueError:
   if pp is None:raise
   ff, rr=modbasis(pp)
   assert ff==frees,(count,r)
   mm=pow(M,-1,pp)
   res=[{k:z.get(k,0)+M*((y.get(k,0)-z.get(k,0))*mm%pp) for k in z.keys()|y.keys()}
        for z,y in zip(res,rr)]
   M*=pp
 return ans


def as_integer(row):
 h=math.lcm(*(x.denominator for x in row.values()))
 return {i:int(c*h) for i,c in row.items()}


def basis(count,exe,profiles):
 vals=[mult(2,r,count) for r in range(3)]
 assert vals=={4:[20,25,8],6:[33,49,20]}[count]
 return [v for r in range(3) for v in fast_panel(r,count,vals[r],exe,profiles)]


def solve(exe):
 profiles=[]
 U=basis(4,exe,profiles)
 M=[L.d(u,PT) for u in U]
 rows=vmat([*M,normal(Z)])
 sel=pivot_rows(rows)
 rank,ker=cl.exact_kernel(sel,54)
 assert rank==34 and len(ker)==20
 irows=list(map(as_integer,rows.values()))
 assert all(not sum(c*v[i] for i,c in row.items()) for row in irows for v in ker)
 piv=next(v for v in ker if v[-1])
 u=L.lin([F(v,piv[-1]) for v in piv[:-1]],U)
 assert L.d(u,PT)==L.lin([-1],[normal(Z)])
 freedom=[v[:-1] for v in ker if not v[-1]]
 assert len(freedom)==19
 K=[L.lin(v,U) for v in freedom]
 assert all(not L.d(v,PT) for v in K)
 V=basis(6,exe,profiles)
 D=[L.d(v,PT) for v in V]
 Md=[*D,*map(normal,K),normal(u)]
 full=vmat(Md)
 chosen=pivot_rows(full)
 rank,ker=cl.exact_kernel(chosen,122)
 assert rank==73 and all(not v[-1] for v in ker)
 coeff=[[v.get(i,F(0)) for i in range(122)] for v in chosen.values()]
 left={i:{j:row[i] for j,row in enumerate(coeff) if row[i]} for i in range(121)}
 lr,lk=cl.exact_kernel(left,len(coeff))
 assert lr==72
 for k in lk:
  z=sum(c*row[-1] for c,row in zip(k,coeff))
  if z:
   lam=[F(c,z) for c in k]
   break
 else:
  raise AssertionError("missing exact left obstruction")
 assert all(not sum(c*row[i] for c,row in zip(lam,coeff)) for i in range(121))
 assert sum(c*row[-1] for c,row in zip(lam,coeff))==1
 def digest(v):
  return sha256(json.dumps([(k,str(c)) for k,c in sorted(v.items())]).encode()).hexdigest()
 return {
   "schema":"p05-full32-cartan-rotation-gauge-second-order-obstruction-v1",
   "first_normal_sha256":FIRST_SHA,"cartan_point":PT,"compact_type":"vector",
   "normal_clifford_word":[6],"normal_gamma_scale":"1/2",
   "degree_two_counts":[2,4,6],"exact_basis_profiles":profiles,
   "first_order":{"basis_dimension":53,"incoming_rank":34,"affine_dimension":19,
                  "particular_coefficients":[str(F(v,piv[-1])) for v in piv[:-1]],
                  "particular_evaluation_sha256":digest(u),
                  "kernel_basis_coefficients":[list(map(str,v)) for v in freedom],
                  "all_selected_kernel_vectors_verified_on_full_first_order_system":True},
   "second_order":{"new_cochains":102,"earlier_affine_freedoms":19,
                   "selected_rows":list(chosen),"selected_augmented_rank":rank,
                   "selected_coefficient_rank":lr,
                   "left_detector_nonzeros":[(i,str(c)) for i,c in enumerate(lam) if c],
                   "left_detector_value_on_Du":"1",
                   "left_detector_zero_on_all_121_unknown_columns":True,
                   "selected_augmented_rows_sparse":[[(i,str(c)) for i,c in sorted(v.items())]
                                                     for v in chosen.values()]},
   "regular_lift_through_order_two":False
 }


def main():
 with TemporaryDirectory(prefix='p05-cartan-trait-') as tmp:
  source=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  exe=str(Path(tmp)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc,'a C++ compiler is needed for the sparse evaluation-basis replay'
  subprocess.run([cc,'-O3','-std=c++17',str(source),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':
 main()
