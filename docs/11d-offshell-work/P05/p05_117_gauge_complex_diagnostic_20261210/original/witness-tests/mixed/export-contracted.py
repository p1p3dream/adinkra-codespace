"""Serialize only the archived representation matrices, never a physical site."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as Q
sys.path[:0]=[sys.argv[1],str(Path.cwd()/'scripts/offshell11')]
import test as t
outer=int(sys.argv[3]);br=[[tuple([a,Q(x)]) for a,x in t.expand_bracket(t.comp[outer,i],0)] for i in range(2)]
ids=sorted({0,outer}|{a for b in br for a,x in b})
names={}
def idx(co):
 if co not in names:names[co]=len(names)
 return names[co]
cs=[[idx(t.comp[a,i]) for i in range(2)] if a in ids else [-1,-1] for a in range(9)]
ts=[[idx(t.tail(outer,i,0,j)) for j in range(2)] for i in range(2)]
operators=[]
for co in names:
 sp,ex=t.theta_comp(co);h=dict(co);operators.append(dict(sp=[[(v,Q(c)) for v,c in x.items()] for x in sp],ex=[[(v,Q(c))for v,c in x.items()] for x in ex],e=[Q((4-r)*h.get(36,0)+r*h.get(37,0))for r in range(5)]))
rs=[[(i,j,Q(x))for (o,i,j),x in t.G[a,9][1].items()] if a in ids else [] for a in range(9)]
act=[[[[v,int(x)]for _,v,_,x in t.E.r_pre(i,u,0)]for u in range(256)]for i in range(16,32)]
D=math.lcm(*[v.denominator for o in operators for k in ['sp','ex']for z in o[k] for _,v in z],*[v.denominator for o in operators for v in o['e']],*[v.denominator for z in rs for _,_,v in z],*[v.denominator for z in br for _,v in z])
def enc(x):
 if isinstance(x,Q):return int(D*x)
 if isinstance(x,(list,tuple)):return list(map(enc,x))
 if isinstance(x,dict):return {k:enc(v)for k,v in x.items()}
 return x
obj=dict(outer=outer,scale=D,theta=enc(operators),br=enc(br),cs=cs,ts=ts,right=enc(rs),act=act,h=[int(t.E.H[i])for i in range(16)])
Path(sys.argv[2]).write_text(json.dumps(obj,separators=(',',':')))
print('static scale',D,'compact matrices',len(operators),'root labels',ids)

# Source geometries in the same normalized frame. Certify the contracted
# compact/mixed tensor by the defining commutators for the whole Spin(8).
if outer==1:
 def mat(a,b):
  z={}
  for power,i,j,x in t.G[a,b][0]: t.put(z,(i,j),x)
  return z
 H=[{}]+[mat(0,a) for a in range(1,9)]; J=[mat(a,9) for a in range(9)]
 eta=[1,1,-1,1,-1,1,-1,1,-1]
 def tensor(z,A,B,w):
  for (i,j),x in A.items():
   for (u,v),y in B.items():t.put(z,(i,j,u,v),w*x*y)
 for a in range(1,9):
  for b in range(a+1,9):
   h=mat(a,b);z={}
   for k in range(1,9):
    tensor(z,t.bracket(h,H[k]),J[k],eta[k]);tensor(z,H[k],t.bracket(h,J[k]),eta[k])
   assert not z,(a,b,len(z))
 channels=[[ [a,j,str(eta[a]*v)] for a in range(1,9) for (j,i),v in H[a].items() if i==g] for g in (15,0)]
 assert all(len(x)==8 for x in channels); assert all(j!=g for ch,g in zip(channels,(15,0)) for a,j,w in ch)
 Path(sys.argv[2]).with_name('channels.json').write_text(json.dumps(channels))
 print('28 compact commutator identities passed; signed channels',channels)
