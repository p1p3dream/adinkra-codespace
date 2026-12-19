import sys, numpy as np
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from stage_frozen_Maxwell_next_recoupled import mask_actions
from solve_frozen_physical_metric_anchor_quotient import sym_action
from run_frozen_Maxwell_complete_packet import J
f=Path(sys.argv[1]);Cl=J(f);W=np.load(sys.argv[2]);B=np.load(sys.argv[3])
fr,A=root_matrices(Cl);sw,vw,hw,S,V,H,E,C=fr
ci=lambda k:(W[k][...,0]+1j*W[k][...,1])/int(W[k+'_div'])
vi,si,V3=ci('VI'),ci('SI'),ci('V3')
raw=B['psi540'].reshape(11,32,165,32).astype(np.complex128)
P=np.einsum('va,ub,abfc,fg,dc->vugd',vi,si,raw,V3,si,optimize=True)
g=Cl['gamma_columns']; cc={a:(d,s) for d,(a,s) in enumerate(Cl['C_inverse_columns'])}
G=np.zeros((11,32,32),dtype=np.int64);H0=tuple(combinations_with_replacement(range(11),2))
for a,g0 in enumerate(g):
 for s,(j,z) in enumerate(g0):
  k,u=cc[j];G[a,k,s]=(-1 if a==0 else 1)*z*u
L=np.einsum('va,dj,ads,st->jvt',vi,S,G,S,optimize=True)/4
def cols(Q,n):
 out=np.zeros((n,n),dtype=np.complex128)
 for j,row in enumerate(Q):
  for i,v in row.items():out[i,j]=float(v)
 return out
def twist(AA,lower):
 s=lambda j:-1 if lower and j==0 else 1
 return [{k:v*s(j)*s(k) for k,v in row.items()} for j,row in enumerate(AA)]
def exterior3(X):
 seq=[sum(1<<a for a in j) for j in combinations(range(11),3)]
 at={k:j for j,k in enumerate(seq)};A=np.zeros((165,165),np.complex128)
 for j,k in enumerate(seq):
  for q,c in mask_actions(k,X):A[at[q],j]+=float(c)
 return A
R=np.zeros((66,32,11,32),np.complex128)
for k,(a,b) in enumerate(H0):R[k,:,a,:]+=L[:,b,:];R[k,:,b,:]+=L[:,a,:]
for fp,ff in ((False,False),(False,True),(True,False),(True,True)):
 so=[];ps=[]
 for rt in SIM:
  for sr,vr,hr in A[POS.index(rt)]:
   J0=cols(sr,32);V0=cols(twist(vr,fp),11)
   H1=cols(sym_action(twist(vr,True),H0),66);F3=exterior3(twist(vr,ff))
   left=np.einsum('kh,havs->kavs',H1,R,optimize=True)
   a=np.einsum('kbvs,ba->kavs',R,J0,optimize=True)
   b=np.einsum('kaws,wv->kavs',R,V0,optimize=True)
   c=np.einsum('kavt,ts->kavs',R,J0,optimize=True)
   so.append(int(np.count_nonzero(left-a-b-c)))
   a=np.einsum('vw,wugd->vugd',V0,P,optimize=True)
   b=np.einsum('uv,avfd->aufd',J0,P,optimize=True)
   c=np.einsum('du,atfu->atfd',J0,P,optimize=True)
   y=np.einsum('vugd,gf->vufd',P,F3,optimize=True)
   ps.append(int(np.count_nonzero(a+b+c-y)))
 print('psi-time',fp,'A3-time',ff,'selector',so,'psi',ps,flush=True)
