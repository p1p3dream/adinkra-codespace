#!/usr/bin/env python3
"""Exact invariant degree-two scalar correction vectors in the coupled source."""
import sys,json,collections,itertools,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as src0
import p06_grade24_h3_type768_highest_gate as spin
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/'
blocks=[]
H=json.load(open(b+'coupled_vector_320_even_factor_36_84_highest_v1.json'))['source'];R=json.load(open(b+'coupled_vector_320_radical_highest_k2_v1.json'))['irreps']
def mv(axes,root,spinor=False):
 for pos,old in enumerate(axes):
  moved=(lower.spinor_lower(old,root),1) if spinor else lower.vector_lower(old,root)
  if moved is None or moved[0] is None:continue
  nxt=axes[:pos]+(moved[0],)+axes[pos+1:]
  sign=src0.sign(nxt)
  if sign:yield tuple(sorted(nxt)),sign*moved[1]
def sym(axes,root):
 for pos,old in enumerate(axes):
  moved=lower.vector_lower(old,root)
  if moved is None:continue
  nxt=axes[:pos]+(moved[0],)+axes[pos+1:]
  yield tuple(sorted(nxt)),moved[1]
def step(v,root,typ):
 out=collections.defaultdict(int)
 for key,z in v.items():
  if typ=='nat':
   for n,f in mv(key,root):out[n]+=z*f
  elif typ=='rad':
   for n,f in mv(key,root,True):out[n]+=z*f
  else:
   kind,axes,pk,pax=key
   for n,f in mv(axes,root):out[(kind,n,pk,pax)]+=z*f
   for n,f in mv(pax,root) if pk=='84' else sym(pax,root):out[(kind,axes,pk,n)]+=z*f
 return {k:v for k,v in out.items() if v}
from fractions import Fraction as F
CONFIGS=[(0,[0,0,0,2,-5]),(1,[0,0,5,0,0,33,0,0]),(1,[0,0,1,0,0,0,33,0])]
for CASE,(B,chosen) in enumerate(CONFIGS):
 p=B+2;natkeys=list(itertools.combinations(range(9),p));idx={t:i for i,t in enumerate(natkeys)};rootnat={(0,1) if B==0 else (0,1,2):1}
 rad={tuple(a):z for a,z in R[B]['basis_support']}
 src=collections.defaultdict(int)
 for j,high in enumerate(H[B]['basis']):
  coeff=chosen[j]
  for kind,axes,pk,pax,z in high:src[(kind,tuple(axes),pk,tuple(pax))]+=coeff*z
 src={k:v for k,v in src.items() if v}
 echelon={};acc=[];queue=collections.deque([(rootnat,src,rad,())]);deps=zeros=0
 def reduce(v):
  a={idx[k]:F(z) for k,z in v.items()}
  for pivot,basis in sorted(echelon.items()):
   if a.get(pivot):
    fac=a[pivot]
    for j,z in basis.items():
     a[j]=a.get(j,F(0))-fac*z
     if not a[j]:a.pop(j,None)
  return a
 while queue:
  nat,source,radical,path=queue.popleft()
  if not nat:
   zeros+=1
   if source or radical:raise AssertionError(('zero path mismatch',B,path,len(source),len(radical)))
   continue
  red=reduce(nat)
  if not red:deps+=1;continue
  pivot=min(red);fac=red[pivot];echelon[pivot]={j:z/fac for j,z in red.items()};acc.append((nat,source,radical,path))
  for r in range(4):queue.append((step(nat,r,'nat'),step(source,r,'src'),step(radical,r,'rad'),path+(r,)))
 assert len(acc)==len(natkeys)==(36 if B==0 else 84)
 assert (deps,zeros)==((21,88) if B==0 else (86,167))
 U=[[F(nat.get(key,0)) for key in natkeys] for nat,_,_,_ in acc]
 A=[row+[F(int(i==j)) for j in range(len(U))] for i,row in enumerate(U)];d=len(U)
 for j in range(d):
  k=next((k for k in range(j,d) if A[k][j]),None)
  assert k is not None
  A[j],A[k]=A[k],A[j];z=A[j][j];A[j]=[x/z for x in A[j]]
  for k in range(d):
   if k!=j and A[k][j]:
    z=A[k][j];A[k]=[x-z*y for x,y in zip(A[k],A[j])]
 inv=[row[d:] for row in A]
 assert all(sum(U[i][j]*inv[j][k] for j in range(d))==int(i==k) for i in range(d) for k in range(d))
 path_bad=0
 for nat,source,radical,path in acc:
  for root in range(4):
   nn=step(nat,root,'nat');ss=step(source,root,'src');rr=step(radical,root,'rad')
   coeff=[sum(F(nn.get(natkeys[j],0))*inv[j][k] for j in range(d)) for k in range(d)]
   exp_s=collections.defaultdict(F);exp_r=collections.defaultdict(F)
   for k,z in enumerate(coeff):
    if z:
     for key,val in acc[k][1].items():exp_s[key]+=z*val
     for key,val in acc[k][2].items():exp_r[key]+=z*val
   if {k:v for k,v in exp_s.items() if v}!=ss or {k:v for k,v in exp_r.items() if v}!=rr:path_bad+=1
 assert path_bad==0

 import numpy as np
 import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as br
 f=json.load(open(b+'coupled_vector_320_transverse_form_frame_join_v1.json'))
 n=np.array([[complex(*z) for z in row] for row in f['vector_inverse_numerator']])
 if p==2:
  W=np.array([[n[a,i]*n[b,j]-n[a,j]*n[b,i] for i,j in natkeys] for a,b in natkeys])
 else:W=br.wedge3(n)
 G=W@W.T
 assert all(np.count_nonzero(G[i])==1 for i in range(d))
 S=[];RB=[]
 for t in range(d):
  ss=collections.defaultdict(F);rr=collections.defaultdict(F)
  for i,fac in enumerate(inv[t]):
   if not fac:continue
   for k,z in acc[i][1].items():ss[k]+=fac*z
   for k,z in acc[i][2].items():rr[k]+=fac*z
  S.append({k:z for k,z in ss.items() if z});RB.append({k:z for k,z in rr.items() if z})
 scalar=collections.defaultdict(F)
 for t in range(d):
  u=int(np.flatnonzero(G[t])[0]);fac=F(1,int(G[t,u].real))
  for sk,sv in S[t].items():
   for rk,rv in RB[u].items():scalar[(*sk,rk)]+=fac*sv*rv
 scalar={k:z for k,z in scalar.items() if z}
 from math import lcm,gcd
 den=lcm(*(z.denominator for z in scalar.values()));nums=[int(z*den) for z in scalar.values()];gcdall=gcd(*nums)
 assert scalar and gcdall>0
 badwt=0;badroots=[]
 for (kind,axes,pk,pax,rad),z in scalar.items():
  if tuple(src0.weight(axes)[i]+src0.weight(pax)[i]+sum(spin.sw(a)[i] for a in rad) for i in range(4))!=(0,0,0,0):badwt+=1
 for root in range(4):
  raised=collections.defaultdict(F)
  for (kind,axes,pk,pax,rad),z in scalar.items():
   for nxt,fac in src0.external_roots(kind,axes,root):raised[(kind,nxt,pk,pax,rad)]+=z*fac
   for nxt,fac in src0.physical_roots(pk,pax,root):raised[(kind,axes,pk,nxt,rad)]+=z*fac
   for pos,a in enumerate(rad):
    nxt=spin.spin_raise(a,root)
    if nxt is not None:
     pair=rad[:pos]+(nxt,)+rad[pos+1:];fac=src0.sign(pair)
     if fac:raised[(kind,axes,pk,pax,tuple(sorted(pair)))]+=z*fac
  badroots.append(sum(bool(x) for x in raised.values()))
 assert badwt==0 and badroots==[0]*4
 records=[[kind,list(axes),pk,list(pax),list(rad),int(z*den)//gcdall]
          for (kind,axes,pk,pax,rad),z in sorted(scalar.items())]
 blocks.append({'weight_doubled':H[B]['weight_doubled'],
                'highest_source_coefficients':chosen,
                'natural_module_dimension':d,'dependent_lowering_paths':deps,
                'zero_lowering_paths':zeros,'lowering_path_relations_checked':4*d,
                'lowering_path_residuals':path_bad,'scalar_weight_failures':badwt,
                'raising_residuals':badroots,'scalar_support':len(records),
                'invariant_pairing_denominator':den,'primitive_coefficients':records})

OUT=Path(b)/'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json'
INDEPENDENT=Path(b)/'coupled_vector_320_fk_degree2_36_scalar_kernel_v1.json'
assert blocks[0]['primitive_coefficients']==json.loads(INDEPENDENT.read_text())['primitive_scalar_coefficients']
inputs=[Path(b)/name for name in (
 'coupled_vector_320_even_factor_36_84_highest_v1.json',
 'coupled_vector_320_radical_highest_k2_v1.json',
 'coupled_vector_320_transverse_form_frame_join_v1.json')]
inputs += [Path(lower.__file__),Path(src0.__file__),Path(spin.__file__),Path(__file__)]
inputs += [INDEPENDENT]
report={'schema':'coupled-vector-320-fk-n0-degree2-scalar-kernel-basis-v1',
        'passed':True,'blocks':blocks,
        'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'boundary':'Three explicit invariant radical-degree-two scalar homogeneous vectors from the one 36 and two 84 active-factor kernel directions. Their radical degree-three images and the joint affine third-lift test are checked separately. No DVR or physical result follows.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
                  'supports':[x['scalar_support'] for x in blocks]}))
