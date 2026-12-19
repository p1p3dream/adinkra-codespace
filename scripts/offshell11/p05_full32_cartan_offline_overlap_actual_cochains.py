#!/usr/bin/env python3
"""Evaluate the finite null transition on the actual vector field and 36 parameter."""
import argparse,json,math,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_offline_spin_overlap as C
import p05_full32_cartan_ambient_mixed_length_one as M

A,B,R=C.A,C.B,C.R
E,T,S,N,L,cl,PT=M.E,M.T,M.S,M.N,M.L,M.cl,M.PT
lin=M.lin;h=C.h
d0s=E.K.Q.A.d
def one(x,k):
 return {(r,u,m):v for (r,u,m,e),v in x.items() if e==k}
def projrot(z,n,a):
 return lin(a,[one_block(z,n,i) for i in range(9)])
def one_block(z,n,i):
 return {(r,u,m,e%n):v for (r,u,m,e),v in z.items() if e//n==i}

def direct(T0):
 def act(x):
  y=defaultdict(F)
  for (r,u,m),v in x.items():
   for (mu,i),c in T0.items():
    if mu in m:continue
    s=(mu,)+m;n=tuple(sorted(s))
    for w,z in cl.pc.g(31-i,u).items():
     y[r,w,n]-=F(c*h[i-16],2)*v*z*cl.pc.sign(s)*(-1)**u.bit_count()
  return B.clean(y)
 return act

def applyN(x,theta):
 return lin([1,1],[theta(x),{(r-1,u,m):-r*c for (r,u,m),c in x.items() if r}])

def exponential_polynomial(x,theta):
 # Evaluate e^{-s N'} at the Cartan orbit point. The actual lambda
 # pullback translates the formal radical coordinate z by s; at z=1
 # this is 1+s. Keep its coefficients separately for d0.
 result=defaultdict(lambda:defaultdict(F))
 f=F(1)
 for n in range(18):
  if not x:break
  for (r,u,m),c in x.items():
   for j in range(r+1):result[n+j][r-j,u,m]+=f*c*math.comb(r,j)
  x=theta(x);f=-f/(n+1)
 assert not x
 return {k:B.clean(c) for k,c in result.items() if B.clean(c)}

def compensated(theta,f0,f1,B0,B1):
 assert d0s(B0)==lin([1,-1],[applyN(f0,theta),f1])
 assert d0s(B1)==applyN(f1,theta)
 X=exponential_polynomial(f0,theta)
 transformed=lin([1]*len(X),X.values())
 relative=lin([1,-1],[f0,f1])
 a=exponential_polynomial(B0,theta)
 b=exponential_polynomial(B1,theta)
 # - integral_0^1 e^{-(1-u) N'} (B0-u B1) du
 co=lin([*[F(-1,j+1) for j in a],*[F(1,(j+1)*(j+2)) for j in b]],
        [*a.values(),*b.values()])
 y=lin([1,-1],[transformed,relative])
 assert d0s(co)==y
 assert transformed!=relative
 return {'input_support':len(f0),'first_relative_image_support':len(f1),
  'transformed_literal_support':len(transformed),'finite_relative_readout_support':len(relative),
  'difference_support':len(y),'actual_exact_transgression_support':len(co),
  'actual_exact_transgression_sha256':A.digest(co),'orders_in_finite_comparison':sorted(X),
  'd0_of_finite_transgression_equals_literal_difference':True}

def solve(exe,chart_sha):
 seal=A.read('offline_spin_overlap',chart_sha)
 x=C.charts()
 assert seal['transition_upper_sha256']==A.digest(x['T'])
 coef=x['coeff'];theta=direct(x['T'])
 ws,a36,down,up=T.reduced(36,with_lift=True)
 z,u,w,v,b,tau,om1=E.inputs(exe,ws,a36)
 vu=up(v);tu=up(tau);bu=up(b)
 Gv0,Gv1=M.X.Gv(exe)
 Gw0=M.G36(exe)
 wh=lambda x,n,b:one(projrot(x,n,coef),b)
 def anti0(u):
  c=[coef[i] for i in range(1,9)]
  return lin(c,[one(u,9*i) for i in range(1,9)])
 # Fixed k-null transition on the actual parameter w_01. n s_w=-16 z_0;
 # the scalar readout on n z_0 vanishes for this transition axis.
 g0=wh(Gw0,81,1)
 g1=lin([-16],[wh(Gv0,9,0)])
 param=compensated(theta,one(vu,1),lin([-16],[one(z,0)]),g0,g1)
 # For the vector field e_v0, n e_v0 is the antisymmetric combination
 # sum_a coeff[a] w_{a,0}; it has no trace for this sample.
 vact=M.X.Vact
 ng=E.action(exe,2,u,vact,True)
 bw=wh(ng,9,0)
 beta=anti0(bu)
 bg=wh(Gv1,9,0)
 bfield=lin([1,-1],[bw,beta])
 def dd(x):
  return {(r,u,m):c for (r,u,m,e),c in E.D({(r,u,m,0):v for (r,u,m),v in x.items()}).items()}
 bfield=lin([1,-1],[bfield,dd(bg)])
 # N'(delta) on the 36 parameter gives field homotopy after division by delta.
 n1v=E.action(exe,2,v,a36,True)
 n1vraw=M.up_w(n1v,36,9,up)
 def diagonal_source(x):
  return lin([coef[i]*coef[a] for i in range(9) for a in range(1,9) if coef[i] and coef[a]],
             [one(x,81*i+9*a) for i in range(9) for a in range(1,9) if coef[i] and coef[a]])
 # This includes the full normalized -64 vector parameter readout.
 iv=M.up_w(E.LL.injection(u,down),36,9,up)
 wf=lin([1,1,64,-1],[diagonal_source(n1vraw),applyN(beta,theta),diagonal_source(iv),dd(diagonal_source(Gw0))])
 field=compensated(theta,one(w,0),anti0(tu),bfield,wf)
 return {'schema':'p05-full32-cartan-offline-overlap-actual-cochains-v1',
   'spin_chart_receipt_sha256':chart_sha,'corrected_transition_samples':{'36_parameter':param,'vector_field':field},
   'actual_lambda_pullback_on_dense_evaluation_point':'lambda_rad0 -> lambda_rad0+s lambda_active24; in the evaluated family z -> z+s',
   'raw_transition_extension':'Finite Duhamel with B_raw=Bprime-SH, nilpotent ambient and relative diagonal blocks; active relative output recorded in the spin chart receipt.',
   'scope':'Literal finite corrected cochain comparisons and exact raw finite lift on this single null overlap; no nonnull integration or global cocycle claim.'}

def main():
 p=argparse.ArgumentParser();p.add_argument('chart_receipt_sha256');a=p.parse_args()
 with TemporaryDirectory(prefix='p05-offline-cochain-overlap-') as dd:
  exe=str(Path(dd)/'kernel');cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,a.chart_receipt_sha256),indent=2))
if __name__=='__main__':main()
