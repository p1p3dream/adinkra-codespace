#!/usr/bin/env python3
"""Bounded global gamma/metric m=3 null coefficient rank gate, no dense bases."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import hashlib
import json
import random
import struct

ROOT=Path(__file__).resolve().parents[2]
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
GAMMA_SHA='330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b'
PRIME=65521
C=[(-1)**((i&21).bit_count()) for i in range(32)]
ETA=(0,6,7,8,9,10,1,2,3,4,5)
# 32 spin labels in standard Chevalley order, radical labels have first weight +1.
W=[tuple(1-2*((i>>(4-j))&1) for j in range(5)) for i in range(32)]
EDGES=list(combinations(range(5),2))
CONFIGS={
 'S':(((0,0),(0,1),(1,1),(1,1),(1,1)), ((2,5),range(6),(0,3,4),(0,3,4),(0,3,4))),
 'T':(((0,1),(0,1),(0,1),(1,1),(1,1)), (range(6),range(6),range(6),(0,3,4),(0,3,4))),
}


def sg(word):
 return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])


def clean(x):
 return {k:v for k,v in x.items() if v}


def load_gamma():
 data=GAMMA.read_bytes()
 assert hashlib.sha256(data).hexdigest()==GAMMA_SHA and data[:8]==b'SQPGATE1'
 flat=struct.unpack_from('<11264h',data,72)
 ops=[]
 for i in range(11):
  cols=[]
  for v in range(32):
   col=[(u,2*flat[1024*i+32*u+v]) for u in range(32) if flat[1024*i+32*u+v]]
   assert len(col)<=1
   cols.append(col[0] if col else (-1,0))
  ops.append(cols)

 @lru_cache(None)
 def exterior(word):
  if not word:return [(j,1) for j in range(32)]
  i,*rest=word
  cols=[]
  z=exterior(tuple(rest))
  terms=[((-1)**slot*(4 if i==0 else 2),exterior(tuple(rest[:slot]+rest[slot+1:])))
         for slot,j in enumerate(rest) if ETA[i]==j]
  for j,(u,c) in enumerate(z):
   q=defaultdict(int)
   if c:
    v,d=ops[i][u]
    if d:q[v]+=c*d
   for d,corr in terms:
    v,e=corr[j]
    if e:q[v]-=d*e
   q=clean(q)
   assert len(q)<=1
   cols.append(next(iter(q.items())) if q else (-1,0))
  return cols

 tbl=defaultdict(dict)
 for rank in range(12):
  for word in combinations(range(11),rank):
   for y,(u,z) in enumerate(exterior(word)):
    if z:
     x=31-u
     tbl[x,y,rank][word]=C[x]*z
 for x,y,rank in list(tbl):
  symmetry=-1 if min(rank,11-rank) in (0,3,4) else 1
  assert tbl[x,y,rank]=={w:symmetry*c for w,c in tbl[y,x,rank].items()}
 return tbl


def pure(lam,tbl):
 v=defaultdict(int)
 for i,x in lam:
  for j,y in lam:
   for w,z in tbl.get((i,j,1),{}).items():v[w]+=x*y*z
 return not clean(v)


def sample_probes(tbl,n):
 rng=random.Random(240318)
 perms=[]
 for root in range(5):
  for sign in (-1,1):
   dic={}
   for i,w in enumerate(W):
    weight=list(w);weight[root]+=2*sign
    if root<4:weight[root+1]-=2*sign
    if tuple(weight) in W:dic[i]=W.index(tuple(weight))
   perms.append(dic)
 found=[]
 used=set()
 for b in [j%3 for j in range(n)]:
  for _ in range(1000):
   # Two compatible elementary labels, then a few Spin root unipotents.
   i=rng.randrange(32); j=rng.randrange(32)
   z={i:1,j:1}
   if not pure(tuple(z.items()),tbl):continue
   for __ in range(rng.randrange(5)):
    cand=z.copy()
    dic=rng.choice(perms);scalar=rng.choice((-2,-1,1,2))
    for a,c in z.items():
     if a in dic:cand[dic[a]]=cand.get(dic[a],0)+c*scalar
    cand=clean(cand)
    if len(cand)<=5:z=cand
   lam=tuple(sorted(z.items()))
   targets=set()
   for inds in combinations_with_replacement_local([i for i,_ in lam],3):
    if sum(i<16 for i in inds)!=b:continue
    targets.add(tuple(sum(W[i][ax] for i in inds) for ax in range(1,5)))
   if not targets:continue
   assert pure(lam,tbl)
   for __ in range(240):
    D=tuple(sorted(rng.sample(range(16),5+b)+rng.sample(range(16,32),2-b)))
    wt=tuple(sum(W[i][ax] for i in D) for ax in range(1,5))
    if wt in targets and (lam,D) not in used:
     used.add((lam,D));found.append((lam,D));break
   else:continue
   break
  else:raise AssertionError('not enough pure probes')
 return found


def combinations_with_replacement_local(xs,d):
 if not d:yield ();return
 for j,x in enumerate(xs):
  for r in combinations_with_replacement_local(xs[j:],d-1):yield (x,)+r


@lru_cache(None)
def graphs(need):
 if not any(need):return [(0,)*10]
 i=next(j for j,n in enumerate(need) if n)
 others=list(range(i+1,5))
 out=[]
 def recurse(k,remaining,chosen):
  if k==len(others):
   if remaining:return
   ds=list(need);ds[i]=0
   for j,v in zip(others,chosen):ds[j]-=v
   for residual in graphs(tuple(ds)):
    copy=list(residual)
    for j,v in zip(others,chosen):copy[EDGES.index((i,j))]=v
    out.append(tuple(copy))
   return
  j=others[k]
  for v in range(min(need[j],remaining)+1):recurse(k+1,remaining-v,chosen+(v,))
 recurse(0,need[i],())
 return out


def catalogue(dual=False):
 out=[]
 for kind,(_,rs) in CONFIGS.items():
  options=product(*rs)
  if dual:
   options=(ranks[:i]+(11-ranks[i],)+ranks[i+1:] for ranks in options for i in range(5))
  for ranks in options:
   if sum(ranks)>(20 if dual else 18) or (sum(ranks)-3)%2:continue
   for legs in combinations([i for i,r in enumerate(ranks) if r],3):
    need=tuple(r-(i in legs) for i,r in enumerate(ranks))
    for edge in graphs(need):
     out.append((sum(need),kind,ranks,legs,edge))
 return sorted(set(out))


@lru_cache(None)
def partition_labels(word,sizes):
 if not sizes:return [((),1)] if not word else []
 out=[]
 for subset in combinations(word,sizes[0]):
  rem=tuple(v for v in word if v not in subset)
  for rest,z in partition_labels(rem,sizes[1:]):
   out.append(((subset,)+rest,sg(subset+rem)*z))
 return out


def incident(v,edge):
 return [(k, j if v==i else i,edge[k]) for k,(i,j) in enumerate(EDGES)
         if (v==i or v==j) and edge[k]]


@lru_cache(180000)
def factor(form,pos,inc,pflag):
 out=[]
 sizes=tuple(s for _,_,s in inc)
 for word,z0 in form:
  if pflag:
   if 1 not in word:continue
   z0*=(-1)**word.index(1);word=tuple(x for x in word if x!=1)
  for parts,z in partition_labels(word,sizes):
   keys=[]
   for (k,j,_),part in zip(inc,parts):
    if j<pos:
     image=tuple(ETA[x] for x in part)
     z*=sg(image)*2**sum(bool(x) for x in part)
     part=tuple(sorted(image))
    keys.append((k,part))
   out.append((tuple(keys),z*z0))
 return out


def evaluate_product(opts):
 if any(not x for x in opts):return 0
 available=set(range(5))
 def run(current):
  if not available:return 1
  targets=[(i,[(key,s) for key,s in opts[i]
               if all(k not in current or current[k]==v for k,v in key)]) for i in available]
  i,rows=min(targets,key=lambda p:len(p[1]))
  if not rows:return 0
  available.remove(i);value=0
  for key,z in rows:value+=z*run(current|dict(key))
  available.add(i)
  return value
 return run({})


@lru_cache(None)
def derivative_assign(kind,D):
 typ=CONFIGS[kind][0]
 dl=tuple(sum(x) for x in typ)
 out=[]
 for seq,sgn in partition_labels(D,dl):
  out.append((seq,sgn))
 return out


class Probe:
 def __init__(self,lam,D,tbl):
  self.lam,self.D,self.tbl=lam,D,tbl

 @lru_cache(50000)
 def form(self,typed,d,r):
  pairs=[]
  j=0
  for slot in typed:
   if slot:
    i=d[j];j+=1
    # C maps this spinor to the dual covector on the exterior D label i.
    pairs.append(((31-i,C[31-i]),))
   else:pairs.append(self.lam)
  out=defaultdict(int)
  for i,x in pairs[0]:
   for j,y in pairs[1]:
    for mask,c in self.tbl.get((i,j,r),{}).items():out[mask]+=x*y*c
  return tuple(sorted(clean(out).items()))

 def coefficient(self,graph,reference=False):
  _,kind,ranks,legs,edge=graph
  typed=CONFIGS[kind][0]
  jobs=[]
  for v in range(5):
   inc=tuple(incident(v,edge))
   size=sum(typed[v])
   options={}
   for ds in combinations(self.D,size):
    f=self.form(typed[v],ds,ranks[v])
    if f:
     t=factor(f,v,inc,v in legs)
     if t:options[ds]=t
   if not options:return 0
   jobs.append(options)
  if reference:
   answer=0
   for ds,sgn in derivative_assign(kind,self.D):
    opts=[job.get(d) for job,d in zip(jobs,ds)]
    if all(opts):answer+=sgn*evaluate_product(opts)
   return answer
  # Assign the most restrictive vertices first; the alternating sign is
  # always that of the final partition in original vertex order.
  order=sorted(range(5),key=lambda v:len(jobs[v]))
  terms=[[(d,sum(1<<i for i in d),options) for d,options in jobs[v].items()]
         for v in range(5)]
  ds=[None]*5;opts=[None]*5
  def expand(i,used):
   if i==5:return sg(sum(ds,()))*evaluate_product(opts)
   v=order[i]
   ans=0
   for d,mask,values in terms[v]:
    if not (mask&used):
     ds[v]=d;opts[v]=values
     ans+=expand(i+1,used|mask)
   return ans
  answer=expand(0,0)
  # D label permutations within DD vertices give exactly constant 2^pairs.
  # The exterior operation convention here omits that harmless global factor.
  return answer


def insert(vec,basis,p):
 q=[x%p for x in vec]
 for i,row in sorted(basis.items()):
  if q[i]:
   f=q[i];q=[(x-f*y)%p for x,y in zip(q,row)]
 hit=next((i for i,c in enumerate(q) if c),None)
 if hit is None:return None
 div=pow(q[hit],-1,p)
 basis[hit]=[x*div%p for x in q]
 return hit


def run(limit,n,dual=False,seed_limit=0):
 tbl=load_gamma(); probes=[Probe(a,D,tbl) for a,D in sample_probes(tbl,n)]
 cat=catalogue(dual)
 basis={};chosen=[];done=0
 work=catalogue()[:seed_limit]+cat[:limit]
 for graph in work:
  val=[pr.coefficient(graph) for pr in probes]
  done+=1
  if done%500==0: print("tested",done,flush=True,file=__import__("sys").stderr)
  hit=insert(val,basis,PRIME)
  if hit is not None:
   chosen.append({'graph':graph,'coefficients':val,'pivot_row':hit})
   print('rank',len(basis),'at graph',done,flush=True,file=__import__('sys').stderr)
   if len(basis)==11:break
 return dict(schema='raw-n8-m3-global-gamma-metric-rank-v1',prime=PRIME,
             gamma_sha256=GAMMA_SHA,catalogue_size=len(cat),graphs_checked=done,
             characteristic_zero_rank_lower_bound=len(basis),
             probes=[dict(lambda_point=p.lam,D_exterior=p.D) for p in probes],
             independent_columns=chosen)


if __name__=='__main__':
 ap=argparse.ArgumentParser()
 ap.add_argument('--limit',type=int,default=400)
 ap.add_argument('--probes',type=int,default=24)
 ap.add_argument('--dual',action='store_true')
 ap.add_argument('--seed-limit',type=int,default=0)
 args=ap.parse_args()
 print(json.dumps(run(args.limit,args.probes,args.dual,args.seed_limit),separators=(',',':')))
