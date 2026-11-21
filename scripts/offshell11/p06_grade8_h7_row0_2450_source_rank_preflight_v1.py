#!/usr/bin/env python3
"""Exact full-47 source rank preflight for h7 row 0 to 2450."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-curvature-fourform-grade8-h7-row0-2450-source-rank-preflight-v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 assert not OUT.exists()
 paths=[]
 def load(n):
  p=BASE/n;paths.append(p);d=json.loads(p.read_text());assert d['passed'];return d
 def v(n):
  d=load(n);assert d['source_channels_checked']==47
  a=[Fraction(0)]*47
  for i,x in d['nonzero_source_values']:a[i]=Fraction(x)
  return a
 R=load('actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json')
 h1=[v('actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json')]
 h3=[v(f'actual-image-curvature-fourform-grade8-h3-row0-{x}-full47-'+('dual' if x==296 else 'linear-dual')+'-probe-v1.json') for x in (296,872,920,10646,38507)]
 h3 += [v(f'actual-image-curvature-fourform-grade8-h3-circuit{i}-full47-linear-dual-probe-v1.json') for i in range(1,4)]
 h5=[v(f'actual-image-curvature-fourform-grade8-h5-row0-{x}-full47-'+('dual' if x==296 else 'linear-dual')+'-probe-v1.json') for x in (296,872,10646,386,32771)]
 h5 += [v(f'actual-image-curvature-fourform-grade8-h5-circuit{i}-full47-linear-dual-probe-v1.json') for i in range(1,8)]
 h7=[v(f'actual-image-curvature-fourform-grade8-h7-row0-{x}-full47-dual-probe-h7-v1.json') for x in (296,872,10646,386,32771,920,38507,2)]
 cs=[v(f'actual-image-curvature-fourform-grade8-h7-circuit{i}-full47-linear-dual-probe-h7-v1.json') for i in range(1,4)]
 candidate=v('actual-image-curvature-fourform-grade8-h7-row0-2450-full47-dual-probe-h7-v1.json')
 ranks={}
 for branch in ('plus','minus'):
  C=[e['row'] for e in R['branches'][branch]['C_witnesses']]
  base=C+h1+h3+h5+h7+cs
  ranks[branch]=[exact_rank(base),exact_rank(base+[candidate])]
  assert ranks[branch]==[35,36]
 result={'schema':'p06-grade8-h7-row0-2450-source-rank-preflight-v1','passed':True,
         'literal_row':[0,2450],'ranks_by_branch':ranks,
         'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (*paths,Path(__file__))},
         'scope':'Exact source-side rank only. N6, N4, N2, N0 ambient checks remain separate.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(sha(OUT),ranks)
if __name__=='__main__':main()
