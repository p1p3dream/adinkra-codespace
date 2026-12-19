"""Exact rank witness excluding zero escape on all six probes at (0,0), t=2."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import da,read
from p05_six_silent_one_form_exact import dm
from p05_doublet_gauge_spin32 import s
q,cross_hash=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json','e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
def maps(b):
 T=[mf(6,6,x).to_Matrix() for x in b['unit_return_blocks']]
 C=[mf(3,6,x).to_Matrix() for x in b['invisible_coefficients_before_metric_weights']]
 return [ T[j][:,2:]+s.I/2*T[1][:,:2]*s.Matrix.vstack(*[x[j,2:] for x in C]) for j in (0,2)]

def curve(b):
 A,B=map(dm,maps(b));N=A.hstack(-B).nullspace(divide_last=True).transpose()
 assert A.rank()==B.rank()==4 and A.hstack(-B).rank()==6
 X=N.extract(list(range(4)),[0,1]);Y=N.extract(list(range(4,8)),[0,1]);assert X.hstack(Y).rank()==4
 def at(z):
  x=X*z;y=Y*z;return (A*x).hstack(A*y,B*x)
 return at

import numpy as np
P=1009;ii=next(i for i in range(P) if i*i%P==P-1)
def am(m):
 def cv(z):return (int(z.numerator)*pow(int(z.denominator),-1,P))%P
 a=np.zeros(m.shape,dtype=np.int64)
 for ij,z in m.to_dok().items():a[ij]=(cv(z.x)+ii*cv(z.y))%P
 return a
def det(a):
 a=a.copy()%P;sg=1;d=1
 for c in range(len(a)):
  n=next((i for i in range(c,len(a)) if a[i,c]),None)
  if n is None:return 0
  if n!=c:a[[n,c]]=a[[c,n]];sg=-sg
  v=int(a[c,c]);d=d*v%P
  a[c+1:]=(a[c+1:]-(a[c+1:,c:c+1]*pow(v,-1,P)%P)*a[c])%P
 return sg*d%P
core,h=read('six-rank-three-zero-graph-core-20261202.json','821567d012305f308c5d62a68b864fb246ec17c6a9a56e1f9c6adaa68aae8722')
cases=[]
for b,data in zip(q['sides'],core['side_data']):
 H=am(mf(12,12,data['outer_form_after_middle_zero']));at=curve(b)
 mm=[at(dm(s.Matrix([1,k]))) for k in range(4)]
 rows=[]
 for u in range(4):
  for v in range(4):
   S=H[:6,:6]+v*H[:6,6:]+u*H[6:,:6]+u*v*H[6:,6:]
   rows.append([det(np.block([[S,am(mm[z])],[am(da(mm[w])),np.zeros((3,3),dtype=np.int64)]])) for w in range(4) for z in range(4)])
 value=det(np.array(rows));assert value
 cases.append(dict(side=b['isotype'],evaluation_matrix_mod_p=rows,det_mod_p=value))

ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
args=ap.parse_args()
rep=dict(cross_split_sha256=cross_hash,outer_core_sha256=h,prime=P,image_of_i=ii,grid=[0,1,2,3],
         cases=cases,scope='At rank three, double-zero mismatch and total core rank two, the six chiral-free probes have nonzero escape rank on each side. The rank cap forces exactly one. Other escapes may occur only along its line.')
enc=(json.dumps(rep,indent=2)+'\n').encode();args.out.write_bytes(enc);print(sha256(enc).hexdigest())
