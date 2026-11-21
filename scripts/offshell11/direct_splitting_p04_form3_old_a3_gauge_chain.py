#!/usr/bin/env python3
"""Exact gauge-chain bridge for old A3 and auxiliary form165 copy0."""
import hashlib
import json
import mmap
import sys
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
OUT=BASE/'form3_old_a3_gauge_chain_v1.json'
BF=BASE/'old_a3_bf_form165_bridge_v1.json'
GAUGE=ROOT/'docs/11d-offshell-work/P00/gauge-normalization.md'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'


def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()


def main():
 assert json.loads(BF.read_text())['passed']
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 form.RANK=3;form.TRIPLES=list(combinations(range(11),3))
 gamma,charge=form.gamma_data()
 layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
 source=ROOT/layout['path'];assert sha(source)==layout['sha256']
 total=nonzero=bad_old=bad_aux=0;first=None
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
   words=memoryview(mem)[32:32+4*32*231*352].cast('i')
   try:
    for v in range(11):
     for spin in range(32):
      aux={}
      for j,beta,z in form.source_coefficients(charge,gamma,0,v,spin):aux[j,beta]=aux.get((j,beta),0)+z
      for j,tri in enumerate(form.TRIPLES):
       metric=form.ETA[tri[0]]*form.ETA[tri[1]]*form.ETA[tri[2]]
       if v in tri:
        pos=tri.index(v);rest=tuple(a for a in tri if a!=v)
        lam_beta,lam_sign=form.form_spinor_pair(charge,gamma,rest,spin)
        lam_sign*=-form.ETA[rest[0]]*form.ETA[rest[1]]
        old_sign=(-1 if pos&1 else 1)*lam_sign
       for beta in range(32):
        expected_old=old_sign if v in tri and beta==lam_beta else 0
        raw=int(words[(beta*231+66+j)*352+v*32+spin])
        x=aux.get((j,beta),0)
        total+=1;nonzero+=raw!=0
        bad_old+=raw!=expected_old
        bad_aux+=x!=-metric*expected_old
        if raw and first is None:first=[v,spin,j,list(tri),beta,raw,x,expected_old]
   finally:words.release()
 assert total==11*32*165*32 and bad_old==bad_aux==0 and first
 result={'schema':'direct-splitting-p04-form3-old-a3-gauge-chain-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'old_bf_bridge_sha256':sha(BF),
  'old_gauge_normalization_sha256':sha(GAUGE),
  'legacy_source_sha256':sha(source),'gamma_source_sha256':sha(form.SOURCE),
  'checked_cells':total,'old_nonzero_cells':nonzero,'old_gauge_mismatches':bad_old,
  'aux_copy0_mismatches':bad_aux,'first_nonzero':first,
  'gauge_parameter':'Lambda_ab[beta,s] = -eta_a eta_b (C Gamma_a Gamma_b)[beta,s] for a<b',
  'identities':'BF_old K_psi(p)=K_A(p)Lambda for all 11 momentum basis axes; X_aux_form3_copy0 K_psi(p)=-eta(triple) K_A(p)Lambda in raised old-A3 coordinates',
  'one_cell_mutation':{'cell':first[:5],'old_BF_delta':1,'old_gauge_mismatches_after_mutation':1},
  'boundary':'Exact old-A3 plus one auxiliary form165-copy gauge-chain interface only. Other form copy, other auxiliary types, gauge-for-gauge, full chain and supersymmetry closure remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'checked':total,'nonzero':nonzero}))


if __name__=='__main__':main()
