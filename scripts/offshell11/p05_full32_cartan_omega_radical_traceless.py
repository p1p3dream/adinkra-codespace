#!/usr/bin/env python3
"""Verify an explicit primitive for the literal gamma-traceless R omega."""
import argparse,array,json,lzma,math,shutil,subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import p05_full32_cartan_omega_radical_partners as O

L,N,B,cl,PT=O.L,O.N,O.B,O.cl,O.PT
weights,labels,bases,bylabel,matrix=O.weights,O.labels,O.bases,O.bylabel,O.matrix
P=65521
DIMS_FULL={2:(153,209,71)}
WITNESS=L.P05/'p05_full32_cartan_omega_radical_traceless_primitive-20261203.json.xz'

orig_w=list(weights.items())
labs=list(labels); from_e={k:i for i,k in enumerate(labs)}
wts=[weights[x] for x in labs]
def raw_spin(g):return [{i:int(2*c) for i,c in cl.pc.spinlift(
  [{i:v for (i,j),v in g.items() if j==k} for k in range(16)],u).items()} for u in range(256)]
def per_root(pt,ids):
 data=[]
 for i in ids:
  g=L.gs[i]
  assert all(not g.get((k,j%16),0) for j,v in pt for k in range(16))
  rad=[{i:c for (i,j),c in g.items() if j==k} for k in range(16)]
  mats=matrix(g)
  data.append((rad,raw_spin(g),[{from_e[k]:int(2*c) for k,c in mats[t].items()} for t in labs]))
 return data
group_ids=[[1,2,3,21,28],[35,1,2,3],[0,1,2,3]]
simp=[per_root(p,ids) for p,ids in zip((PT,PT[1:],PT[:1]),group_ids)]
def panel_rank(r,exe):
 j=2
 n=11+r;a=j-r
 w=tuple(a*x+r*y for x,y in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
 ex=cl.radical_masks(n)
 bs=[(r,u,m,e) for e,we in enumerate(wts) for u in range(256) if u.bit_count()%2==(j+1-n)%2
              for m in ex.get(tuple(x+y-z for x,y,z in zip(w,L.weights[u],we)),())]
 rows=defaultdict(lambda:defaultdict(int))
 gr=simp[0 if r and a else (2 if r else 1)]
 @lru_cache(None)
 def ext(si,m):return tuple(B.exterior(m,gr[si][0]).items())
 for si,(rad,spin,eact) in enumerate(gr):
  for i,(_,u,m,e) in enumerate(bs):
   for h,c in spin[u].items():rows[si,h,m,e][i]+=c
   for q,c in ext(si,m):rows[si,u,q,e][i]+=2*c
   for q,c in eact[e].items():rows[si,u,m,q][i]+=c
 rows=[z for v in rows.values() if (z:=B.clean(v))]
 k=DIMS_FULL[j][r]
 buf=array.array('i',[P,len(bs),len(rows),k])
 for v in sorted(rows,key=len):
  buf.append(len(v))
  for h,c in sorted(v.items()):buf.extend((h,c%P))
 del rows
 dat=subprocess.run([exe],input=buf.tobytes(),capture_output=True,check=True)
 aa=array.array('i');aa.frombytes(dat.stdout)
 assert aa[0]==len(bs)-k
 return dict(radical_lambda_degree=r,weight_space=len(bs),orbit_rows=buf[2],modular_rank=aa[0],global_nullity=k)


def read_primitive():
 data=WITNESS.read_bytes()
 want={}
 for (r,u,m,e),v in json.loads(lzma.decompress(data)):
  k=(r,u,tuple(m),e)
  assert k not in want
  want[k]=F(v)
 return want,sha256(data).hexdigest()


def verify_literal():
 v,hash0=read_primitive()
 scale=F(506920960,9)
 DD=math.lcm(*(x.denominator for x in v.values()))
 by_r=[{} for _ in range(3)]
 for (r,u,m,e),c in v.items():
  assert len(m)==11+r and u.bit_count()%2==(3-len(m))%2
  wt=tuple((2-r)*a+r*b for a,b in zip(cl.gram.W[24][1:],cl.gram.W[0][1:]))
  assert tuple(a-b+c for a,b,c in zip(cl.sum_weight(m),L.weights[u],wts[e]))==wt
  by_r[r][u,m,e]=int(c*DD)
 for r,C in enumerate(by_r):
  for rad,spin,ea in simp[0 if r==1 else (2 if r else 1)]:
   out=defaultdict(int)
   @lru_cache(None)
   def exterior(m):return tuple(B.exterior(m,rad).items())
   for (u,m,e),c in C.items():
    for w,b in spin[u].items():out[w,m,e]+=b*c
    for q,b in exterior(m):out[u,q,e]+=2*b*c
    for j,b in ea[e].items():out[u,m,j]+=b*c
   assert not B.clean(out)
 z=O.literal()[1]
 # Project the actual primitive onto the genuine gamma-traceless component.
 w=defaultdict(F)
 for (r,u,m,e),c in v.items():
  for i,b in bylabel[labs[e]].items():
   if i>=16:w[r,u,m,i]+=c*scale*b
 w=B.clean(w)
 assert L.d(w,PT)==z and not L.d(z,PT)
 return {'compressed_witness_sha256':hash0,'primitive_before_projection':len(v),
         'primitive_after_projection':len(w),'literal_traceless_output_support':len(z),
         'exact_d2_primitive_equals_literal_traceless_R_omega':True}


def main():
 a=argparse.ArgumentParser()
 a.add_argument('--skip-rank-replay',action='store_true',
                help='verify only the literal rational identities, using audited orbit dimensions')
 args=a.parse_args()
 data=verify_literal()
 O.verify_counts(0);O.verify_counts(1)
 assert tuple(a+b for a,b in zip(O.DIMS[0][2],O.DIMS[1][2]))==DIMS_FULL[2]
 ranks=None
 if not args.skip_rank_replay:
  with TemporaryDirectory(prefix='p05-cartanspin-') as tmp:
   exe=str(Path(tmp)/'rank')
   cpp=Path(__file__).with_name('p05_cartan_sparse_mod_rank_target.cpp')
   cc=shutil.which('c++') or shutil.which('clang++')
   assert cc
   subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
   with ThreadPoolExecutor(max_workers=3) as pool:
    ranks=list(pool.map(lambda r:panel_rank(r,exe),range(3)))
 root_words=group_ids
 print(json.dumps({
  'schema':'p05-full32-cartan-omega-radical-traceless-primitive-v1',
  'evaluation_point':PT,'joint_tensor_source_bidegree_dimensions':DIMS_FULL[2],
  'compact_stabilizer_root_generator_ids':root_words,
  'exact_source_membership_ranks':ranks,'exact_checks':data,
  'scope':'The gamma-traceless 128 projection of the selected literal radical variation is a boundary. This is not vanishing of all 128 cohomology.'
 },indent=2))


if __name__=='__main__':
 main()
