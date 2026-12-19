from pathlib import Path
import sys,numpy as np
from itertools import combinations_with_replacement
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from solve_frozen_physical_metric_anchor_quotient import sym_action
from evaluate_frozen_Maxwell_top_metric import seal_inputs
from solve_frozen_Maxwell_global_metric_bands import exact_metric_setup
from stage_frozen_Maxwell_weighted_rows import sumw
D=Path(sys.argv[1]);W=np.load(sys.argv[2]); path=Path(sys.argv[3]);metric_dir=Path(sys.argv[4])
_,data=seal_inputs(D,path/'highest-weight-stage.json',path/'exact-kernel.json')
_,den,A,_=exact_metric_setup(data)
frame,r=root_matrices(data['Clifford'])
sw,vw,hw,S,V,H,E,C=frame
pair=tuple(combinations_with_replacement(range(11),2))
X=W['VI']
vi=X[...,0]+1j*X[...,1]
R=np.array([[vi[i,a]*vi[j,b]+(vi[i,b]*vi[j,a] if a!=b else 0) for i,j in pair] for a,b in pair])
M=A@R
w=np.asarray([sumw(vw,k) for k in pair],dtype=np.int16)
a,b,c=np.nonzero(M)
pred=w[c]+np.asarray(sw)[a]
print('Cartan entries',len(a),'bad',int(np.count_nonzero(np.any(pred!=np.asarray(hw)[b],axis=1))),flush=True)
def sp(Q,n):
 x=np.zeros((n,n),dtype=np.complex128)
 for k,t in enumerate(Q):
  for j,z in t.items():x[j,k]=float(z)
 return x
for tag,flip,mul in (
 ('standard',lambda x:1,lambda x,y:1),
 ('time flip',lambda x:-1 if x==0 else 1,lambda x,y:1),
 ('half offdiagonal',lambda x:1,lambda x,y:.5 if x!=y else 1),
 ('double offdiagonal',lambda x:1,lambda x,y:2 if x!=y else 1),
 ('time flip half',lambda x:-1 if x==0 else 1,lambda x,y:.5 if x!=y else 1)):
 # Compare the literal symbol and a rescaled geometric convention.
 G=M*np.asarray([mul(*k) for k in pair])[None,None,:]
 bad=[]
 for rt in SIM:
  i=POS.index(rt)
  for s,v,h in r[i]:
   K=sp(s,32);L=sp(h,320)
   v=[{j:z*flip(j)*flip(k) for j,z in row.items()} for k,row in enumerate(v)]
   P=sp(sym_action(v,pair),66)
   a=np.einsum('du,uhk->dhk',K,G,optimize=True)
   b=np.einsum('kl,dhl->dhk',P,G,optimize=True)
   c=np.einsum('dhk,hj->djk',G,L,optimize=True)
   q=(a+b)-c
   bad.append(int(np.count_nonzero(q)))
 print(tag,bad,flush=True)
