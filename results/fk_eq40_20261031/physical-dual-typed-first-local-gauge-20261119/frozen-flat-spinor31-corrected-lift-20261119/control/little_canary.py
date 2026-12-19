from pathlib import Path
import numpy as np,sys,json
from math import lcm
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict,deque
from stage_frozen_Maxwell_B5_endpoint import POS,root_matrices
from stage_frozen_Maxwell_anchor_relations import step
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
P=257; ii=16; w,o=map(Path,sys.argv[1:])
cl=json.load(open('results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json'))
sw,vw,hw,_,S,V,H=action_basis(cl); eta=np.array([-1]+[1]*10)
Z=np.load(w/'prior-stage.npz'); B=Z['B'][...,1]*ii%P
O=np.load(w/'verified-axis/exact-leading-sources.npz')
W=json.load(open(Path((w/'all-bands-two-local').read_text().strip())/'exact-bands-witness.json'))
def mod(q):
 q=Q(q)
 return q.numerator*pow(q.denominator,-1,P)%P
fc={int(j):(mod(a)+ii*mod(b))%P for j,a,b in W['selected_lift_support']}
x={(int(m),int(h)):sum(z*int(O['X'][k,j]) for j,z in fc.items())%P for k,(m,h,_) in enumerate(O['source_keys'])}; x={k:v for k,v in x.items() if v}
assert len(x)>0
trans=[j for j in range(11) if j not in (7,8)]
F=list(combinations(trans,2)); pos={a:j for j,a in enumerate(F)}
ops=[]
_,rr=root_matrices(cl)
for a,z in zip(POS,rr,strict=True):
 if a[3]:continue
 for s,v,h in z:
  d=lcm(*(x.denominator for A in (s,v,h) for q in A for x in q.values()))
  ops.append(tuple(tuple({i:int(x*d) for i,x in b.items()} for b in A) for A in (s,v,h)))
def az(dst,s,x):
 for k,v in x.items():
  q=(dst.get(k,0)+s*v)%P
  if q:dst[k]=q
  else:dst.pop(k,None)
def v2(c,a):
 out={}
 for k,z in c.items():
  A=list(F[k])
  for j,t in enumerate(A):
   for v,q in a[t].items():
    B=list(A); B[j]=v
    if B[0]==B[1]:continue
    h=pos[tuple(sorted(B))]
    az(out,z*q*(1 if B[0]<B[1] else -1),{h:1})
 return out
pv={}; Qe=deque([({pos[1,3]:1},x)])
while Qe:
 v,x=Qe.popleft()
 for k,(r,s) in sorted(pv.items()):
  f=v.get(k,0)
  if f:az(v,-f,r);az(x,-f,s)
 if not v:continue
 j=min(v); a=pow(v[j],-1,P); v={k:a*c%P for k,c in v.items()}; x={k:a*c%P for k,c in x.items()}
 pv[j]=(v,x)
 if len(pv)==36:break
 for A,L,C in ops:
  u=v2(v,L)
  if u:Qe.append((u,step(x,(A,C),False)))
assert len(pv)==36
def one(k):
 z={k:1}; src={}
 for t,(r,s) in sorted(pv.items()):
  f=z.get(t,0)
  if f:az(z,-f,r);az(src,f,s)
 assert not z
 return src
G=gamma_matrices(cl)*eta[:,None,None]; gram=V.T@np.diag(eta)@V
g=np.einsum('ai,abc->ibc',V,G); gd=np.einsum('ai,abc->ibc',np.linalg.inv(gram),g)
si=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
def right(s,j):
 y=defaultdict(int)
 for (m,h),v in s.items():
  if not m>>j&1:y[m|1<<j,h]+=(-1)**((m>>(j+1)).bit_count())*v
  for k,b in enumerate(B[:,j]):
   if b and m>>k&1:y[m^(1<<k),h]+=(-1)**((m>>(k+1)).bit_count())*v*int(b)
 return {k:x%P for k,x in y.items() if x%P}
total={}
for k,(a,b) in enumerate(F):
 z=si@(gd[a]@gd[b]-gd[b]@gd[a])@S[:,31]/2
 for j,t in enumerate(z):
  if t:az(total,mod(t.real)+ii*mod(t.imag),right(one(k),j))
keys=np.asarray([(m,h,0) for m,h in total],dtype=np.uint32)
np.savez_compressed(o/'little-input.npz',source_keys=keys,X=np.asarray(list(total.values()),dtype=np.int64)[:,None])
print('explicit transported right source support',len(total))
a=Path((w/'spinor31-first-local').read_text().strip()); L=json.load(open(a/'layout.json'))
from stage_frozen_Maxwell_anchor_relations import exact_actions
_,roots=exact_actions(cl,[3,1,0,2,4])
for r in (32,30,28):
 sub={k:x for k,x in total.items() if k[0].bit_count()==r}
 d=1+(32-r)//2; print('grade',r,len(sub))
 for j,(_,E,F) in enumerate(roots):
  for tag,power,op in (('E',d+1 if j==0 else 1,E),('F',2 if j in (0,4) else 1,F)):
   u=sub
   for _ in range(power):u=step(u,op,False)
   print(j,tag,sum(1 for v in u.values() if v%P),end='; ')
 print()
