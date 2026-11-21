#!/usr/bin/env python3
"""Exact additional grade-ten h8 dressed target row from archived unit sources."""

import hashlib
import json
from pathlib import Path

import p06_grade14_h6_geometric_target_preflight as geom_api
import p06_grade14_h6_q2_target_preflight as q2_api
import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-reused-grade14-row2452-target-v1.json'
SOURCE=[
 ('q2-theta18-00010',128),
 ('q2-theta18-00010-copy1',128),
 ('q2-theta18-10100',128),
 ('q4-theta22-00010',32),
 ('q6-theta26-00010',8),
 ('q8-theta30-00010',2),
]


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
 values=[]; paths=[fock.PBW,fock.GAMMA]
 for name,scale in SOURCE:
  path=BASE/f'actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin'
  source=q2_api.read(path,b'P06F14O1') if name.startswith('q2-') else geom_api.read(path,b'P06F14O1')
  assert all(v%scale==0 for v in source.values())
  prepared=fock.terms(sorted((mask,value//scale) for mask,value in source.items()))
  after={}
  for state,factor in right_q.right_charge_input(2452).items():
   for out,value in fock.source_action(state,prepared).items():
    after[out]=after.get(out,0)+factor*value
  after={k:v for k,v in after.items() if v}
  image,_=right_q.left_f_after_t(after,pbw,inverse)
  values.append(image.get(1641,0));paths.append(path)
 assert values==[55756800,-1378713600,4082073600,-10222080,-908160,-5280]
 assert values[0]%8==0
 dressed=[values[1],-values[0]//8,*values[2:]]
 receipt={
  'schema':'p06-grade10-h8-reused-grade14-row2452-target-v1',
  'passed':True,
  'scope':'Literal raw right-Q->T->Fhat target row2452->1641 on six grade14 h6 source lines, mapped to six s-dressed g10 h8 coordinates. No primitive q2 theta14 target or correction inference.',
  'literal_row':[2452,1641],
  'grade14_six_source_values':values,
  'grade10_six_dressed_source_values':dressed,
  'copy2_geometric_ratio':-8,
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
 }
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
