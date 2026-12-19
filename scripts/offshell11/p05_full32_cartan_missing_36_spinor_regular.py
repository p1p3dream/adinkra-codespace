#!/usr/bin/env python3
"""Verify the paired regular single-charge identities for the length-one 36."""
import argparse,json,shutil,subprocess
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_missing_36_spinor_return as W

K,T,S,Q,A,B,N,G=W.K,W.T,W.S,W.Q,W.A,W.B,W.N,W.G
lin=W.lin;d0=W.d0;D=W.D

def solve(exe,hash0,checkpoint=None):
 seal=A.read('missing_36_spinor_return',hash0)
 assert all(x['compatible'] for x in seal['results'])
 assert tuple(x['type'] for x in seal['results'])==W.TYPES
 C,dets,coeff=W.gamma_return()
 assert seal['return_coefficient_sha256']==[A.digest(x) for x in C]
 ws,a36,down=T.representation(36)
 gs=S.groups(N.gs,a36)
 v,p,chi=W.inputs(exe,ws,gs)
 beta=W.read_beta()
 X,_=K.panel(exe,2,5,ws,gs)
 n=len(X)
 b=lin(map(F,beta['coefficients']),[X[j] if j<n else {} for j in beta['selected_columns']])
 assert A.digest(b)==beta['T_sha256'][1]
 del X
 tau=K.tau(down)
 om1=D(b)
 assert [A.digest(x) for x in (tau,om1)]==beta['Omega_sha256']
 assert lin([1,1],[D(v),d0(b)])==tau
 proj=W.spectral(B.compact_lie(),a36)
 res=[]
 for old in seal['results']:
  ty=old['type']
  ww,act,tr=W.reduction(ty,proj[ty],ws,a36)
  group=S.groups(N.gs,act);X=[]
  for k in range(2):
   x,row=S.panel(1,k,2,ww,group,W.dim(1,2,k,ty),exe,spinor=True)
   assert row==old['source_profiles'][k]
   X+=x
  r=lin(map(F,old['coefficients']),[X[i] for i in old['indices']])
  assert A.digest(r)==old['primitive_sha256']
  del X
  def R(x,n):return tr(W.R(x,n))
  def Cspin(x):return tr(W.cartan_return(x,C,down))
  z0=lin([1,1],[R(v,False),Cspin(p[0])])
  assert A.digest(z0)==old['literal_sha256'] and d0(r)==z0
  z1=lin([1,1,1],[R(b,False),R(v,True),Cspin(p[1])])
  z2=R(b,True)
  q0=lin([1,-1],[D(r),z1]);q1=lin([-1],[z2])
  y0=lin([1,-1],[R(tau,False),Cspin(chi[0])])
  y1=lin([1,1,-1],[R(tau,True),R(om1,False),Cspin(chi[1])])
  y2=R(om1,True)
  assert [d0(q0),lin([1,1],[D(q0),d0(q1)]),D(q1)]==[y0,y1,y2]
  assert [d0(r),lin([1,-1],[D(r),q0]),lin([-1],[q1])]==[z0,z1,z2]
  row={'type':ty,'r_support':len(r),'r_sha256':A.digest(r),
    'q_support':[len(q0),len(q1)],'q_sha256':[A.digest(q0),A.digest(q1)],
    'Z_support':[len(z0),len(z1),len(z2)],'Y_support':[len(y0),len(y1),len(y2)],
    'field_verified_coefficients':[0,1,2],'parameter_verified_coefficients':[0,1,2]}
  res.append(row)
  S.note('regular paired identities',ty,row['q_support'],row['Y_support'])
  if checkpoint:checkpoint.write_text(json.dumps(res,indent=2)+'\n')
 return {'schema':'p05-full32-cartan-missing-36-spinor-regular-v1',
  'null_return_sha256':hash0,'bockstein_sha256':W.BETA,'results':res,
  'scope':'Individual charge compatibility for the selected length-one 36 and fixed scalar spinor return; not an enlarged action or a bracket result.'}

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('null_receipt_sha256')
 ap.add_argument('--checkpoint',type=Path)
 args=ap.parse_args()
 with TemporaryDirectory(prefix='p05-36-spinor-regular-') as dd:
  exe=str(Path(dd)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,args.null_receipt_sha256,args.checkpoint),indent=2))
if __name__=='__main__':main()
