#!/usr/bin/env python3
"""Check an exact gamma contraction minor and actual joined closure pivots."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import argparse
import hashlib
import json

import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import build_quartic_pure_spinor_raw_n8_m3_pivot_rows as pc
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT=Path(__file__).resolve().parents[2]
PIVOTS=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-m3-pivot-rows-20261201.json'
PIVOTS_SHA='15d837f23b14ac2e88f85171877636741728d1af0ff04a7afbc992b2378d6a7c'
NONZERO_GRAPHS=(12,20,61,97,373,690,741,829)


def rows_digest(obj):
 return hashlib.sha256(obj.read_bytes()).hexdigest()


def bareiss(mat):
 a=[row.copy() for row in mat];sign=1;d=1;n=len(a)
 for k in range(n-1):
  i=next(i for i in range(k,n) if a[i][k])
  if i!=k:a[i],a[k]=a[k],a[i];sign=-sign
  b=a[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    z=a[i][j]*b-a[i][k]*a[k][j]
    assert z % d==0
    a[i][j]=z//d
   a[i][k]=0
  d=b
 return sign*a[-1][-1]


def pick(tbl,selection):
 if selection:
  saved=json.loads(Path(selection).read_text())
  probes=[gram.Probe(tuple(tuple(t) for t in q['lambda_point']),tuple(q['D_exterior']),tbl)
          for q in saved['probes']]
  symbols=[]
  for c in saved['independent_columns']:
   g=c['graph'];symbols.append((g[0],g[1],tuple(g[2]),tuple(g[3]),tuple(g[4])))
 else:
  probes=[gram.Probe(a,d,tbl) for a,d in gram.sample_probes(tbl,24)]
  cat=gram.catalogue()
  symbols=[cat[i-1] for i in NONZERO_GRAPHS]
 return probes,symbols


def exact_columns(tbl,probes,symbols):
 basis={};exact=[];pivot=[]
 for probe in probes:assert gram.pure(probe.lam,tbl)
 for g in symbols:
  c=[pr.coefficient(g) for pr in probes]
  hit=gram.insert(c,basis,gram.PRIME)
  assert hit is not None
  pivot.append(hit);exact.append(c)
 square=[[c[i] for c in exact] for i in sorted(pivot)]
 for i in sorted(pivot):
  for g,c in zip(symbols,exact):
   assert probes[i].coefficient(g,reference=True)==c[i]
 z=bareiss(square)
 assert z%gram.PRIME
 return exact,sorted(pivot),z


def closure_pivots(tbl,symbols):
 assert rows_digest(PIVOTS)==PIVOTS_SHA
 raw=json.loads(PIVOTS.read_text())
 inverse=[[F(i) for i in row] for row in raw['pivot_inverse']]
 references=[[F(q['reference_m4_probe']['row'][v]) for v in (1,2,3)]
             for q in raw['panels']]
 outputs=[]
 for g in symbols:
  R={t:[] for t in ('44','84')}
  A={t:[] for t in ('44','84')}
  evaluated=0
  for p in raw['panels']:
   pr=p['reference_m4_probe']
   lam=tuple(sorted([(16+i,1) for i in pr['active_sum_labels']]+[(pr['radical_label'],1)]))
   assert gram.pure(lam,tbl)
   u=gram.Probe(lam,(),tbl)
   memo={}
   for typ in ('44','84'):
    for kind,save in (('b0_dR',R),('b1_dA',A)):
     z=F(0)
     for active,radical,value in p['rows_by_source_and_differential'][typ+'_'+kind]:
      # Crossing from A-then-R into sorted R-then-A gives + in both
      # panels: their A,R degrees are (2,5) and (1,6).
      assert len(active)*len(radical)%2==0
      d=tuple(radical)+tuple(16+a for a in active)
      if d not in memo:
       u.D=d;memo[d]=u.coefficient(g)
      z+=F(value)*memo[d]
     save[typ].append(z)
   evaluated+=len(memo)
  entry={'graph':g,'evaluated_coordinates':evaluated,'products':{}}
  for typ in ('44','84'):
   q=[r+a for r,a in zip(R[typ],A[typ])]
   dc=[-sum(a*b for a,b in zip(row,q)) for row in inverse]
   assert all(q[i]+sum(references[i][j]*dc[j] for j in range(3))==0
              for i in range(3))
   entry['products'][typ]=dict(dR=[str(x) for x in R[typ]],dA=[str(x) for x in A[typ]],
                              q=[str(x) for x in q],delta_m4=[str(x) for x in dc])
  outputs.append(entry)
 return outputs


def b2_closure_witness(tbl,symbols):
 # Fixed certified pure point, target b=2, highest odd active dual.
 lam=((9,1),(14,1),(31,1))
 out=tuple(range(1,16))
 assert gram.pure(lam,tbl)
 d,weights,*_=pc.active_data()
 even=pc.highest_duals(d,weights)
 assert rows_digest(pc.M4)==pc.M4_SHA
 m4=json.loads(pc.M4.read_text())
 source,_=pc.source_maps(d,even,m4)
 cols=[u for u in range(256) if u.bit_count()%2==1 and weights[u]==(3,1,1,1)]
 rows=defaultdict(dict)
 for j,u in enumerate(cols):
  for r in range(4):
   for v,c in d[r][u].items():rows[r,v][j]=c
 rank,vec=exact_kernel(rows,len(cols))
 assert rank+1==len(cols) and len(vec)==1
 high=pc.clean(dict(zip(cols,vec[0])))
 assert high=={127:1}
 coeffR=[defaultdict(F),defaultdict(F)]
 coeffA=[defaultdict(F),defaultdict(F)]
 for j in range(16):
  row={u:sum(high.get(v,0)*c for v,c in pc.g(j,u).items())
       for u in range(256) if u.bit_count()%2==0}
  for i,u in enumerate(pc.evaluate_source(pc.clean(row),source)):
   for rad,rscale in lam[:2]:
    coeff={}
    pc.add_eval(coeff,rad,u,out,6)
    for word,c in coeff.items():
     # d_R crosses the one active factor in the b=1 source symbol.
     coeffR[i][word+(16+j,)]-=c*rscale
   if j==15:
    coeff={}
    pc.add_eval(coeff,None,u,out,7)
    for word,c in coeff.items():coeffA[i][word]+=c
 probe=gram.Probe(lam,(),tbl)
 a_all=[];r_all=[]
 for g in symbols:
  memo={}
  for rdict,adict in zip(coeffR,coeffA):
   scores=[]
   for coef in (rdict,adict):
    z=F(0)
    for d,v in coef.items():
     if not v:continue
     if d not in memo:
      probe.D=d;memo[d]=probe.coefficient(g)
     z+=v*memo[d]
    scores.append(z)
   r_all.append(scores[0]);a_all.append(scores[1])
 row=[a+r for a,r in zip(a_all,r_all)]
 assert any(row)
 return dict(lambda_point=lam,output_wedge=out,odd_dual_highest=high,
             dR=[str(x) for x in r_all],dA=[str(x) for x in a_all],
             residual=[str(x) for x in row],
             scope='Necessary b=2 closure witness; m4 contributes only in b<=1.')


def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--selection')
 args=ap.parse_args()
 tbl=gram.load_gamma()
 probes,symbols=pick(tbl,args.selection)
 exact,pivot,z=exact_columns(tbl,probes,symbols)
 products=closure_pivots(tbl,symbols)
 print(json.dumps(dict(
       schema='raw-n8-m3-gamma-contraction-exact-minor-and-joined-products-v1',
       prime=gram.PRIME, gamma_sha256=gram.GAMMA_SHA, pivots_sha256=PIVOTS_SHA,
       probes=[dict(lambda_point=q.lam,D_exterior=q.D) for q in probes],
       minor_rows=pivot,determinant=str(z),determinant_mod_prime=z%gram.PRIME,
       characteristic_zero_rank=len(symbols),character_upper_bound=11,
       independent_columns=[dict(graph=g,coefficients=c) for g,c in zip(symbols,exact)],
       actual_product_closure_rows=products,
       b2_closure_witness=b2_closure_witness(tbl,symbols),
       partition_coefficient_crosschecks=len(symbols)**2,
       boundary='Exact independent global symbols and three joined closure rows. No remaining closure or span assertion.'
       ),separators=(',',':')))


if __name__=='__main__':
 main()
