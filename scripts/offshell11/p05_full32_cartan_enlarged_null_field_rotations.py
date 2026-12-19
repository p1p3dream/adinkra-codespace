#!/usr/bin/env python3
"""Test the literal scalar and vector field readouts under null rotation."""
import json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_enlarged_null_parameter_spinors as P

S,Q,A,B,L,cl,N,PT=P.S,P.Q,P.A,P.B,P.L,P.cl,P.N,P.PT
C=S.C
lin=L.lin
BRACKETS='fc28e61e7268ab32f9660352fe0292f52032d8e1fb132a16724a491a503d3049'
PARAM='245e7539b9a8ea182a3f15ba98f275d7b5701534996adde66c9e050ff14ecc7f'

def moment_panel(x):
 return {(r,u,m,9*a+b):v for (r,u,m,a,b),v in x.items()}

def covs(n):
 V=C['Counter'](C['V'])
 if n==1:return C['Counter']({0:1})
 if n==9:return V
 if n==36:return C['power'](C['V'],2,True)
 assert n==44
 return C['power'](C['V'],2)-C['Counter']({0:1})

def dims(j,count,n):
 U=C['U'];R=covs(n)
 return [sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](min(j-r,r)-i)),
           tuple(j+2*(k<i) for k in range(4))) for i in range(min(j-r,r)+1))
         for r in range(j+1)
         for rem in [C['tensor'](C['tensor'](C['spin'],C['power'](U,count-r,True)),R)]]

def rawact(rad):
 M={(i,j):c for j,col in enumerate(rad) for i,c in col.items()}
 V=N.dual(M)
 out=[]
 for j in range(81):
  a,b=divmod(j,9);v=defaultdict(F)
  for i,c in V[a].items():v[9*i+b]+=c
  for i,c in V[b].items():v[9*a+i]+=c
  out.append(B.clean(v))
 return out

def reduced(typ,with_lift=False):
 G,I=Q.A.Q.metric()
 idx={1:0,44:1,36:2}[typ]
 pj=[{e:v for (_,_,_,e),v in Q.A.Q.project({(0,0,(),i):F(1)},G,I)[idx].items()} for i in range(81)]
 weights=[tuple(a+b for a,b in zip(N.vw[i//9],N.vw[i%9])) for i in range(81)]
 bins=defaultdict(list)
 for i,w in enumerate(weights):bins[w].append(i)
 old=[];recon={}
 for inds in bins.values():
  z=[];ix=[]
  for i in inds:
   if B.rank(B.matrix([*z,pj[i]]),len(z)+1)>len(z):
    ix.append(len(old));old.append(pj[i]);z.append(pj[i])
  for i in inds:
   c=L.solve(z,pj[i]) if pj[i] else []
   recon[i]={j:v for j,v in zip(ix,c) if v}
   assert lin(recon[i].values(),[old[j] for j in recon[i]])==pj[i]
 assert len(old)==typ
 def act(rad):
  return S.matprod([recon[i] for i in range(81)],S.matprod(rawact(rad),old))
 def down(x):return S.on_spectator(recon,x)
 out=([weights[next(iter(x))] for x in old],act,down)
 return (*out,lambda x:S.on_spectator(old,x)) if with_lift else out

def representation(ty):
 if ty!=9:return reduced(ty)
 def act(rad):return N.dual({(i,j):v for j,c in enumerate(rad) for i,v in c.items()})
 return N.vw,act,lambda x:x

def screen(exe,Z,n,ct,allowed=None):
 ws,act,down=representation(n)
 gs=S.groups(N.gs,act)
 X=[];profiles=[]
 y=down(Z)
 assert not Gd(y)
 if allowed is not None:allowed=down(allowed)
 for r,k in enumerate(dims(2,ct,n)):
  x,profile=S.panel(2,r,ct,ws,gs,k,exe);X+=x;profiles.append(profile)
 Y=[Gd(z) for z in X]
 W=Y+([allowed] if allowed is not None else [])
 rows=B.matrix([*W,y]); pick=S.modpiv(rows)
 n0=sum(j<len(X) for _,j,_ in pick)
 n1=sum(j<len(W) for _,j,_ in pick);n2=len(pick)
 S.note('field',n,ct,len(y),len(X),n0,n1,n2)
 out=dict(type=n,count=ct,source_profiles=profiles,literal_support=len(y),literal_sha256=A.digest(y),
          modular_ranks=[n0,n1,n2])
 if n1==n2:
  used=[j for _,j,_ in pick];selected=[r for r,j,v in pick]
  c=L.solve([W[j] for j in used],y,selected)
  out['shared_allowed_coefficient']=str(c[used.index(len(X))]) if len(X) in used else '0'
  prim=lin(c,[X[j] if j<len(X) else {} for j in used])
  assert lin([1,F(out['shared_allowed_coefficient'])],[Gd(prim),allowed or {}])==y
  out.update(compatible=True,primitive_sha256=A.digest(prim),primitive_support=len(prim),
      selected_columns=used,coefficients=list(map(str,c)))
 else:
  X1=[]
  for r,k in enumerate(dims(1,ct,n)):
   x,profile=S.panel(1,r,ct,ws,gs,k,exe);X1+=x;profiles.append(profile)
  pred=B.matrix([Gd(x) for x in X1])
  pp=S.modpiv(pred)
  assert len(X)-len(pp)==n0,(len(X),len(pp),n0)
  assert n2>n0+int(allowed is not None) or n1==n0
  if n2<=n0+int(allowed is not None):
   # The allowed line is already a boundary. Certify that over Q, not mod p.
   bs=[i for r,i,v in pick if i<len(X)]
   rr=[r for r,i,v in pick if i<len(X)]
   c=L.solve([Y[i] for i in bs],allowed,rr)
   assert lin(c,[Y[i] for i in bs])==allowed
   out['allowed_already_boundary_coefficients']=list(map(str,c))
  out.update(compatible=False,characteristic_zero_boundary_rank=n0,
    previous_minor=S.minor(pred,pp),augmented_minor=S.minor(rows,pick))
 return out

def Gd(x):return Q.D(x)
def solve(exe):
 sc,us,w,_=Q.bind()
 rr=A.read('rotation_gauge_second_order',P.T.A.SECOND)
 archived=A.read('changed_vector_complex',P.V.CHANGED_SHA)
 X=[v for r,k in enumerate((20,25,8)) for v in N.panel(
      2,r,PT,P.T.S.groups[0 if r==1 else (r and 2 or 1)],k,False,count=4)]
 uv=lin(map(F,rr['first_order']['particular_coefficients']),X)
 v=P.T.D(uv)
 assert A.digest(v)==archived['evaluation_sha256']['omega']
 assert not Gd(v)
 A.read('enlarged_pullback_audit',BRACKETS)
 A.read('enlarged_null_parameter_spinors',PARAM)
 ys=N.rotate(3,w,PT)
 r=[{'input':'omega_s',**screen(exe,ys,9,4)}]
 yv=moment_panel(P.rotate(v,False,3))
 hh,I=Q.A.Q.metric()
 # Put the actual scalar into the normalized singlet tensor, not a reheated parameter ratio.
 allowed={(r,u,m,e):x*c for (r,u,m),x in w.items() for e,c in I.items() if c}
 for ty in (1,36,44):
  r.append({'input':'omega_v',**screen(exe,yv,ty,5,allowed if ty==1 else None)})
 return {'schema':'p05-full32-cartan-enlarged-null-field-rotations-v1',
  'scalar_input_receipt_sha256':Q.SIG_SHA,'vector_input_receipt_sha256':P.V.CHANGED_SHA,
  'field_screens':r,
  'scope':'Actual enlarged null field readout in Cartan H3, without fixing field coefficients from the parameter test.'}
def main():
 with TemporaryDirectory(prefix='p05-enlarged-null-field-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))
if __name__=='__main__':main()
