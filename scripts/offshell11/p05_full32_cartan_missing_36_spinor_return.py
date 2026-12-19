#!/usr/bin/env python3
"""Spinor return and genuine parameter screen for the length-one 36."""
import argparse,json,math,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_missing_36_first_bockstein as K
import p05_full32_cartan_scalar_spinor_charge_gate as G

T,S,Q,A,B,L,cl,P,N,PT=K.T,K.S,K.Q,K.A,K.B,K.L,K.cl,K.P,K.N,K.PT
C=S.C;O=P.O
lin=L.lin
BETA='4e1fd5af5426094d4e8a5db21f9e0cdd25be30bf4418d95d2cb953e1aa1e4fb1'
FIELD=K.FIELD
h=cl.pc.metric_signs()
D=K.D; d0=K.d0
TYPES=(16,128,432)
labels=range(36*16)

def gamma_return():
 ar=A.read('enlarged_null_field_rotations',FIELD)
 c=F(next(x['shared_allowed_coefficient'] for x in ar['field_screens'] if x['type']==1))
 assert c
 G0,g=Q.A.Q.metric()
 # A_i(v) in the physical charge index i and archived old spinor basis.
 mats=[[{s:h[i]*row[v,15-i] for s,row in enumerate(O.bases[:16]) if (v,15-i) in row}
        for i in range(16)] for v in range(9)]
 def dot(x,y):
  return sum(a*b*g.get(9*i+j,0) for i,a in x.items() for j,b in y.items())
 points=[{0:F(1)}]+[{0:F(1),i:F(1)} for i in range(1,9)]
 direct=[];dets=[]
 for x in points:
  n=dot(x,x)
  M=[lin(x.values(),[mats[v][i] for v in x]) for i in range(16)]
  det=K.T.Q.ct.determinant([[z.get(s,0) for z in M] for s in range(16)])
  assert n and det
  inv=[L.solve(M,{s:F(1)}) for s in range(16)]
  direct.append([{i:n*c*z for i,z in enumerate(col) if z} for col in inv])
  dets.append(str(det))
 R=[direct[0]]+[[lin([1,-1],[a,b]) for a,b in zip(x,direct[0])] for x in direct[1:]]
 coeff=[defaultdict(F) for _ in range(16)]
 for a,b,i in product(range(9),range(9),range(16)):
  A1=lin(mats[b][i].values(),[R[a][s] for s in mats[b][i]])
  A2=lin(mats[a][i].values(),[R[b][s] for s in mats[a][i]])
  assert lin([1,1],[A1,A2])==B.clean({i:2*c*g.get(9*a+b,0)})
  for j,z in lin([F(1,2),F(-1,2)],[A1,A2]).items():
   coeff[i][9*a+b,j]+=z
 return [B.clean(x) for x in coeff],dets,str(c)

def read_beta():
 x=A.read('missing_36_first_bockstein',BETA)
 assert x['first_bockstein_hits_tau'] and x['annihilator']=='(delta)'
 return x

def inputs(exe,ws,gs,need_b=False):
 x=read_beta()
 n=145
 A2,_=K.panel(exe,2,3,ws,gs)
 co=x['count_three_source']['representatives_coordinates_in_ghost_two_basis']
 ci=x['coefficients'][x['selected_columns'].index(n)]
 assert len(co)==1
 v=lin([F(ci)*F(z) for z in co[0]],A2)
 assert not d0(v) and A.digest(v)==x['T_sha256'][0]
 sig,u,w,_=Q.bind()
 old=A.read('scalar_partner_second_radical',G.T.PREV)['spinor_length_one']
 C1,_=S.panel(1,0,0,S.W,S.groups(B.compact_lie(),lambda z:z),1,exe,spinor=True)
 a=lin(map(F,old['cleanup_coefficients']),C1)
 assert A.digest(a)==old['a_sha256']
 p0=lin([1,-1,-1],[D(a),Q.radical(u),S.R1(sig)])
 p1=lin([-1],[S.R1(u)])
 assert [A.digest(z) for z in (p0,p1)]==old['primitive_sha256']
 if not need_b:return v,(p0,p1),(Q.radical(w),S.R1(w))
 raise NotImplementedError

def R(x,normal):
 out=defaultdict(F)
 for (r,u,m,a),v in x.items():
  sg=(-1)**u.bit_count()
  if normal:
   z=((i,m[:j]+m[j+1:],sg*(-1)**j) for j,i in enumerate(m))
  else:
   z=((15-i,tuple(sorted((i,)+m)),sg*h[i]*cl.pc.sign((i,)+m))
      for i in range(16) if i not in m)
  for i,n,c in z:out[r,u,n,16*a+i]+=c*v
 return B.clean(out)

def cartan_return(x,cf,down):
 by=defaultdict(list)
 for i,row in enumerate(cf):
  for (a,j),c in row.items():by[15-j].append((a,15-i,c*h[i]*h[j]))
 cols=[defaultdict(F) for _ in range(16)]
 for (r,u,m,e),v in x.items():
  for a,i,c in by[e]:cols[i][r,u,m,a]+=c*v
 return {(r,u,m,16*a+i):v for i,c in enumerate(cols)
   for (r,u,m,a),v in down(B.clean(c)).items()}

def joint(rad,a36):
 V=a36(rad);out=[]
 for a in range(36):
  for i in range(16):
   t=defaultdict(F)
   for b,v in V[a].items():t[16*b+i]+=v
   for j,v in rad[i].items():t[16*a+j]+=v
   out.append(B.clean(t))
 return out

def spectral(gs,a36):
 tr=[[sum(v*b.get((j,i),0) for (i,j),v in a.items()) for b in gs] for a in gs]
 coords=[{j:F(v) for j,v in enumerate(x) if v} for x in tr]
 inv=[L.solve(coords,{k:F(1)}) for k in range(36)]
 rep=[joint([{i:v for (i,j),v in a.items() if j==k} for k in range(16)],a36) for a in gs]
 cas=[defaultdict(F) for _ in labels]
 for i,xx in enumerate(inv):
  for j,c in enumerate(xx):
   if c:
    for k,z in enumerate(S.matprod(rep[i],rep[j])):
     for l,d in z.items():cas[k][l]+=c*d
 cas=list(map(B.clean,cas))
 eye=[{i:F(1)} for i in labels]
 ev={16:F(9,4),128:F(9,2),432:F(25,4)}
 proj={}
 for typ,x in ev.items():
  z=eye
  for tt,y in ev.items():
   if tt!=typ:
    M=[lin([1/(x-y),-y/(x-y)],[a,b]) for a,b in zip(cas,eye)]
    z=S.matprod(M,z)
  assert sum(v.get(i,0) for i,v in enumerate(z))==typ
  assert S.matprod(z,z)==z
  proj[typ]=z
 assert all(lin([1,1,1],[proj[t][i] for t in TYPES])==eye[i] for i in labels)
 # A trace-dual Casimir commutes with the Lie algebra; certify on simple generators.
 for rad in cl.pc.label_maps()[:8]:
  A0=joint(rad,a36)
  assert all(S.matprod(A0,z)==S.matprod(z,A0) for z in proj.values())
 return proj

def reduction(typ,P0,ws,a36,with_lift=False):
 ww=[tuple(x+y for x,y in zip(w,u)) for w in ws for u in S.W]
 bins=defaultdict(list)
 for i,w in enumerate(ww):bins[w].append(i)
 old=[];recon={}
 for ii in bins.values():
  selected=[];z=[]
  for i in ii:
   if B.rank(B.matrix([*z,P0[i]]),len(z)+1)>len(z):
    selected.append(len(old));old.append(P0[i]);z.append(P0[i])
  for i in ii:
   c=L.solve(z,P0[i]) if P0[i] else []
   recon[i]={j:v for j,v in zip(selected,c) if v}
   assert lin(recon[i].values(),[old[j] for j in recon[i]])==P0[i]
 assert len(old)==typ
 def act(rad):
  return S.matprod([recon[i] for i in labels],S.matprod(joint(rad,a36),old))
 out=([ww[next(iter(x))] for x in old],act,lambda x:S.on_spectator(recon,x))
 return (*out,lambda x:S.on_spectator(old,x)) if with_lift else out

def character(ty):
 V=C['Counter'](C['V']);U=C['Counter'](C['U'])
 if ty==16:return U
 uv=C['tensor'](U,V)-U
 if ty==128:return uv
 return C['tensor'](U,C['power'](C['V'],2,True))-uv-U

def dim(j,count,r,ty):
 M=C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),character(ty))
 n=min(r,j-r)
 return sum((-1)**i*C['mult'](C['tensor'](M,C['symV'](n-i)),tuple(j+2*(k<i) for k in range(4))) for i in range(n+1))
def screen(exe,ty,z,ws,act,profiles):
 g=S.groups(N.gs,act);X=[]
 for r in range(2):
  a,q=S.panel(1,r,2,ws,g,dim(1,2,r,ty),exe,spinor=True);X+=a;profiles.append(q)
 Y=[d0(x) for x in X]
 rows=B.matrix([*Y,z]);piv=S.modpiv(rows)
 r1=sum(c<len(X) for _,c,_ in piv);r2=len(piv)
 S.note('36 parameter residue',ty,len(z),r1,r2)
 if r1==r2:
  used=[j for _,j,_ in piv];picked=[r for r,_,_ in piv]
  co=L.solve([Y[j] for j in used],z,picked)
  r=lin(co,[X[j] for j in used]);assert d0(r)==z
  return r,{'compatible':True,'rank_over_good_prime':[r1,r2],
            'primitive_support':len(r),'primitive_sha256':A.digest(r),
            'indices':used,'coefficients':list(map(str,co))}
 rank,ker,_,rr=K.exact_kernel(Y)
 assert rank==r1
 return None,{'compatible':False,'characteristic_zero_boundary_rank':rank,
              'augmented_minor':S.minor(rows,piv)}

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--type',type=int,choices=TYPES)
 ap.add_argument('--checkpoint',type=Path)
 args=ap.parse_args()
 with TemporaryDirectory(prefix='p05-36-spinor-return-') as dd:
  exe=str(Path(dd)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  cf,dets,c=gamma_return()
  ws,a36,down=T.representation(36)
  gs=S.groups(N.gs,a36)
  v,p,chi=inputs(exe,ws,gs)
  z=lin([1,1],[R(v,False),cartan_return(p[0],cf,down)])
  assert not d0(z)
  proj=spectral(B.compact_lie(),a36)
  results=[]
  for ty in ((args.type,) if args.type else TYPES):
   ww,act,transform=reduction(ty,proj[ty],ws,a36)
   y=transform(z)
   profiles=[]
   _,ans=screen(exe,ty,y,ww,act,profiles)
   results.append({'type':ty,'literal_sha256':A.digest(y),'literal_support':len(y),'source_profiles':profiles,**ans})
   if args.checkpoint:args.checkpoint.write_text(json.dumps(results,indent=2)+'\n')
   if not ans['compatible']:break
  print(json.dumps({'schema':'p05-full32-cartan-missing-36-spinor-return-v1',
   'length_one_receipt_sha256':BETA,'field_rotation_receipt_sha256':FIELD,
   'diagonal_gamma_determinants':dets,'field_scalar_return_coefficient':c,
   'symmetric_gamma_matrix_identities_checked':9*9*16,
   'return_coefficient_sha256':[A.digest(x) for x in cf],
   'scope':'Literal null parameter compatibility with the fixed length-one lift; no new field or bracket claim.',
   'results':results},indent=2))

if __name__=='__main__':main()
