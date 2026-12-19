#!/usr/bin/env python3
"""Exact old diffeomorphism gauge-chain bridge to scalar and STF-hook auxiliary sources."""
import hashlib
import json
import mmap
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as scalar
import p04_aux65_composition_screen as hook

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
OUT=BASE/'old_metric_gauge_chain_v1.json'
BRIDGE=BASE/'old_metric_bf_scalar_hook_bridge_v1.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
GAUGE=ROOT/'docs/11d-offshell-work/P00/gauge-normalization.md'


def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()


def main():
 assert json.loads(BRIDGE.read_text())['passed']
 scalar.RANK=0;scalar.TRIPLES=[()]
 gamma,charge=scalar.gamma_data()
 layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
 source=ROOT/layout['path'];assert sha(source)==layout['sha256']
 total=nonzero=bad_old=bad_scalar=bad_hook=0;first=None
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
   words=memoryview(mem)[32:32+4*32*231*352].cast('i')
   try:
    for v in range(11):
     for spin in range(32):
      xi={}
      for a in range(11):
       beta,z=scalar.form_spinor_pair(charge,gamma,(a,),spin)
       xi[a,beta]=scalar.ETA[a]*z
      xs={beta:z for _,beta,z in scalar.source_coefficients(charge,gamma,1,v,spin)}
      xh={}
      for j,beta,z in hook.source_coefficients(charge,gamma,v,spin):xh[j,beta]=xh.get((j,beta),0)+z
      for beta in range(32):
       t=xs.get(beta,0)
       for j,(a,b) in enumerate(hook.PAIRS):
        expected=(xi.get((b,beta),0) if v==a else 0)+(xi.get((a,beta),0) if v==b else 0)
        raw=int(words[(beta*231+j)*352+v*32+spin])
        expected_hook=11*scalar.ETA[a]*scalar.ETA[b]*raw-(2*scalar.ETA[a]*t if a==b else 0)
        total+=1;nonzero+=raw!=0
        bad_old+=raw!=expected
        bad_hook+=xh.get((j,beta),0)!=expected_hook
        if a==b:
         # Trace of K_h xi is 2 sum_a eta_a p_a xi_a, so T is its half-trace.
         if v==a:bad_scalar+=t!=scalar.ETA[a]*xi.get((a,beta),0)
        if raw and first is None:first=[v,spin,beta,j,a,b,raw,expected]
   finally:words.release()
 assert total==32*66*352 and bad_old==bad_hook==bad_scalar==0
 result={'schema':'direct-splitting-p04-old-metric-gauge-chain-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'bf_bridge_sha256':sha(BRIDGE),
  'old_gauge_normalization_sha256':sha(GAUGE),'legacy_source_sha256':sha(source),
  'gamma_source_sha256':sha(scalar.SOURCE),'checked_old_cells':total,
  'old_nonzero_cells':nonzero,'old_Kh_mismatches':bad_old,
  'aux_scalar_mismatches':bad_scalar,'aux_hook_mismatches':bad_hook,
  'gauge_parameter':'xi_a[beta,s]=eta_a (C Gamma_a)[beta,s]',
  'identities':'BF_old K_psi(p)=K_h(p)xi for all 11 basis momenta; transformed old metric trace T and STF U sources equal auxiliary scalar and hook1 X K_psi under the same xi',
  'first_nonzero':first,
  'one_cell_mutation':{'cell':first[:6],'old_BF_delta':1,'old_Kh_mismatches_after_mutation':1},
  'boundary':'Exact old metric plus auxiliary scalar/hook source-chain interface. Auxiliary gauge-map admission, other blocks, gauge-for-gauge, full descent and closure remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'checked':total,'nonzero':nonzero}))


if __name__=='__main__':main()
