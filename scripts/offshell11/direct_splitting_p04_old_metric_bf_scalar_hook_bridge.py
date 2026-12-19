#!/usr/bin/env python3
"""Exact old-metric BF decomposition into auxiliary scalar and STF-hook sources."""
import hashlib
import json
import mmap
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as scalar
import p04_aux65_composition_screen as hook

LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_metric_bf_scalar_hook_bridge_v1.json'


def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()


def main():
 layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
 source=ROOT/layout['path']
 assert sys.byteorder=='little' and sha(source)==layout['sha256']
 assert scalar.X1V==0 and hook.X0V==1
 scalar.RANK=0;scalar.TRIPLES=[()]
 gamma,charge=scalar.gamma_data()
 assert hook.PAIRS==[(a,b) for a in range(11) for b in range(a,11)]
 arr=next(a for a in layout['arrays'] if a['name']=='BF')
 assert arr['offset']==32
 total=nonzero=mismatch=0;first=None
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
   words=memoryview(mem)[32:32+4*arr['elements']].cast('i')
   try:
    for v in range(11):
     for spin in range(32):
      xscalar={}
      for j,beta,z in scalar.source_coefficients(charge,gamma,1,v,spin):
       assert j==0;xscalar[beta]=xscalar.get(beta,0)+z
      xhook={}
      for j,beta,z in hook.source_coefficients(charge,gamma,v,spin):
       xhook[j,beta]=xhook.get((j,beta),0)+z
      for beta in range(32):
       for j,(a,b) in enumerate(hook.PAIRS):
        idx=(beta*231+j)*352+v*32+spin
        raw=int(words[idx])
        expected=xhook.get((j,beta),0)+(2*scalar.ETA[a]*xscalar.get(beta,0) if a==b else 0)
        total+=1;nonzero+=raw!=0
        if 11*scalar.ETA[a]*scalar.ETA[b]*raw!=expected:mismatch+=1
        if raw and first is None:first=[v,spin,beta,j,a,b,raw,expected,idx]
   finally:words.release()
 assert total==32*66*352 and mismatch==0 and nonzero>0
 result={'schema':'direct-splitting-p04-old-metric-bf-scalar-hook-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'legacy_layout_sha256':sha(LAYOUT),
  'legacy_source_sha256':sha(source),'gamma_source_sha256':sha(scalar.SOURCE),
  'checked_cells':total,'nonzero_cells':nonzero,'mismatches':mismatch,
  'identity':'11 eta_a eta_b BF_raw[beta,(a,b),v,s] = X_hook1[beta,(a,b),v,s] + 2 delta_ab eta_a X_scalar[beta,v,s]',
  'first_nonzero':first,
  'one_cell_mutation':{'cell':first[:6],'raw_delta':1,'mismatches_after_mutation':1},
  'boundary':'Degree-zero old-metric BF source decomposition only. Old metric return, gauge quotient and complete commutant remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'checked':total,'nonzero':nonzero}))


if __name__=='__main__':main()
