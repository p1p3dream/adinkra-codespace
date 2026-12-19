#!/usr/bin/env python3
"""Full pure degree-five annihilator certificate from a single compact orbit."""
from hashlib import sha256, file_digest
from itertools import combinations, combinations_with_replacement
from functools import lru_cache
from collections import defaultdict, deque, Counter
import json

import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as A

p, ii = 65521, 24297
words = list(combinations(range(16),5))
wi = {w:i for i,w in enumerate(words)}

def inputs():
    for name,digest in A.BINDS.items():
        with (A.R/name).open('rb') as f:
            assert file_digest(f,'sha256').hexdigest()==digest
    frame='h_spinor_1760_physical_join_v1'
    basis='device_report.json.basis.bin'
    G=A.load(frame,16392,(11,32,32),'i1',b'H1760MJ1',basis).astype(np.int64)
    C=A.load(frame,16392+11264,(32,32),'i1',b'H1760MJ1',basis).astype(np.int64)
    CG=C@G
    assert ii**2%p==p-1
    assert not (CG[:,16,16]-CG[:,18,18]).any()
    assert not (CG[:,16,18]+CG[:,18,16]).any()
    assert not (G[0]-G[1])[:,:16].any()
    E=A.load('component_susy_euler_polynomial_v1',56,(66,232,232),'<i2',b'EQSUSYP1')
    axes=list(combinations_with_replacement(range(11),2))
    x=np.zeros(232,dtype=np.int64)
    for i in ((0,0),(0,1),(1,1)):
        x[axes.index(i)]=1
    raw=(E[0]-E[1]+E[11])@x
    assert all(raw[axes.index((i,i))]==4 for i in range(2,11))
    assert np.count_nonzero(raw)==9
    return G,raw[:231]

def evalrows(y):
    l0,l1=16,18
    qb=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    J=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
             (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    pairs={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    @lru_cache(None)
    def mat(stage,j):
        if stage==0:
            return qb[j].T.astype(np.int64)%p
        if stage==2:
            return qb[j].astype(np.int64)%p
        T={1:J,3:HB,4:H2,5:H3}[stage]
        a=T[pairs[tuple(sorted((j,l0)))]].astype(np.int64)
        b=T[pairs[tuple(sorted((j,l1)))]].astype(np.int64)
        a=a+ii*b
        if stage==3:
            a*=np.array([3]*11+[4]*55)[:,None]
        return a%p
    @lru_cache(None)
    def val(xs):
        if not xs:
            return y
        a=0
        for i,j in enumerate(xs):
            a=a+(-1)**i*(mat(len(xs)-1,j)@val(xs[:i]+xs[i+1:]))
        return a%p
    return np.array([[int(val(w+(a,))[0]) for w in words]
                     for a in range(16,32)],dtype=np.int64)

def eigen(g):
 hs=[(ii*g[i]@g[i+1])[:16,:16]%p for i in (2,4,6,8)]
 Is=np.eye(16,dtype=np.int64)
 for h in hs:
  assert np.array_equal(h@h%p,Is)
 ws=[];cols=[];duals=[]
 from itertools import product
 for w in product((1,-1),repeat=4):
  Q=Is
  for j,s in enumerate(w):
   Q=Q@(Is+s*hs[j])%p
  fst=np.argwhere(Q)[0]
  j,k=map(int,fst)
  c=Q[:,k]*pow(int(Q[j,k]),-1,p)%p
  v=Q[j,:]*pow(16,-1,p)%p
  assert v@c%p==1 and np.count_nonzero(c)==2
  ws.append(w);cols.append(c);duals.append(v)
 B=np.array(cols,dtype=np.int64).T;D=np.array(duals,dtype=np.int64)
 assert np.array_equal(D@B%p,Is)
 return ws,B,D

def convert(Y,B):
 cols=[[(int(i),int(B[i,j])) for i in np.nonzero(B[:,j])[0]] for j in range(16)]
 from itertools import product
 out=np.zeros_like(Y)
 for j,w in enumerate(words):
  for vals in product(*(cols[i] for i in w)):
   q=tuple(i for i,_ in vals)
   if len(set(q))!=5:continue
   c=1
   for _,v in vals:c=c*v%p
   sig=(-1)**sum(a>b for i,a in enumerate(q) for b in q[i+1:])
   out[:,j]=(out[:,j]+sig*c*Y[:,wi[tuple(sorted(q))]])%p
 return out

def structure(g,ws,B,D):
 roots=[]
 for c in (-1,1):
  for i in range(4):
   roots.append(tuple(2*c*(j==i)-2*c*(i<3 and j==i+1) for j in range(4)))
 compact=[D@(g[a]@g[b])[:16,:16]@B%p for a,b in combinations(range(2,11),2)]
 shifts={}
 for r in roots:
  for x in compact:
   vals=[[(i,int(x[i,j])) for i in range(16) if x[i,j] and tuple(a-b for a,b in zip(ws[i],ws[j]))==r] for j in range(16)]
   if any(vals):
    shifts[r]=vals
    break
 assert len(shifts)==8
 weights=[tuple(sum(ws[i][j] for i in w) for j in range(4)) for w in words]
 blocks=defaultdict(list)
 for j,w in enumerate(weights):blocks[w].append(j)
 indices={i:k for w,v in blocks.items() for k,i in enumerate(v)}
 # Form rows by source weight w and degree root r, using covector right action.
 blocksR={}
 for r,gen in shifts.items():
  for w,src in blocks.items():
   dst=tuple(x+y for x,y in zip(w,r))
   if dst not in blocks:continue
   terms=[]
   for ht,j in enumerate(src):
    word=words[j]
    for z,x in enumerate(word):
     for y,c in gen[x]:
      if y in word:continue
      v=word[:z]+(y,)+word[z+1:]
      s=(-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
      terms.append((ht,indices[wi[tuple(sorted(v))]],s*c%p))
   mat=np.zeros((len(src),len(blocks[dst])),dtype=np.int64)
   for i,j,c in terms:mat[i,j]=(mat[i,j]+c)%p
   if np.any(mat):blocksR[w,r]=dst,mat
 return blocks,roots,blocksR

def rankclos(Y,blocks,roots,maps):
 piv={w:{} for w in blocks}
 todo=deque()
 def ins(w,x):
  Q=piv[w]
  while np.any(x):
   k=int(np.flatnonzero(x)[0]); c=x[k]
   if k in Q:
    x=(x-c*Q[k])%p
   else:
    if any(j<k for j in np.flatnonzero(x)):raise AssertionError()
    v=x*pow(int(c),-1,p)%p
    Q[k]=v
    todo.append((w,v))
    return
 for w,inds in blocks.items():
  for y in Y[:,inds]:ins(w,y)
 seed=len(todo)
 count=0
 while todo:
  w,v=todo.popleft();count+=1
  for r in roots:
   u=tuple(a-b for a,b in zip(w,r))
   if (u,r) in maps:
    w1,M=maps[u,r];assert w1==w
    ins(u,M@v%p)
 return piv,seed,count

def main():
    g,y=inputs()
    Y=evalrows(y)
    ws,B,D=eigen(g)
    rows=convert(Y,B)
    blocks,roots,maps=structure(g,ws,B,D)
    piv,seed,rank=rankclos(rows,blocks,roots,maps)
    assert len(blocks)==512 and seed==192 and rank==len(words)==4368
    assert all(len(piv[w])==len(inds) for w,inds in blocks.items())
    r0=Y[31-16,wi[(1,2,4,7,14)]]
    assert int(r0)==25044
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-pure-degree5-annihilator-v1',
        'archives_sha256':A.BINDS,
        'domain':'pure radical Lambda^5(16), scalar word coefficients',
        'prime':p,'sqrt_minus_one':ii,
        'pure_active_point_gaussian_labels':[[16,1,0],[18,0,1]],
        'seed_rows':len(Y),'seed_rows_nonzero_entries':int(np.count_nonzero(Y)),
        'seed_rows_sha256_little_endian_i8':sha256(Y.astype('<i8').tobytes()).hexdigest(),
        'compact_weight_blocks':len(blocks),
        'weight_block_size_census':dict(sorted(Counter(map(len,blocks.values())).items())),
        'Cartan_projection_initial_rank':seed,'simple_root_directions':len(roots),
        'compact_orbit_rank_mod_prime':rank,'characteristic_zero_pure_kernel_dimension':0,
        'scope':'Proves full pure radical degree-five injectivity by the theta-one output alone; does not decide mixed active-matrix coefficients.',
    },indent=2))


if __name__=='__main__':
    main()
