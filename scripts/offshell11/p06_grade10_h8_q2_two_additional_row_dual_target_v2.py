#!/usr/bin/env python3
"""Selected h8 q2 theta14 target rows by inverse-transpose exterior duals."""

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json'
FORWARD=BASE/'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE=BASE/'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE=ROOT/'results/p06_grade12_filtered_rotor_d18'
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-q2-two-additional-row-dual-target-v2.json'
ROWS=((5864,10390),(5864,27070))


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 source=json.loads(SOURCE.read_text());assert source['passed'] and len(source['entries'])==3
 entries=[]
 for item in source['entries']:
  path=ROOT/item['payload'];assert sha(path)==item['payload_sha256']
  entries.append((item['name'],read(path,b'P06F14I1')))
 states,starts,sizes,offsets,matrix=fock.load_pbw()
 reverse={out:[] for _,out in ROWS}
 for index,state in enumerate(states):
  for j in range(sizes[index]):
   outindex=starts[index]+j;out=states[outindex]
   if out not in reverse:continue
   raw=matrix[offsets[index]+j];assert raw%256==0
   factor=raw//256+(660 if outindex==index else 0)
   if factor:reverse[out].append((state,factor))
 result=[];paths=[SOURCE,FORWARD,INVERSE,EXE,fock.PBW]
 for inp,out in ROWS:
  functional=defaultdict(int)
  for state,rf in right_q.right_charge_input(inp).items():
   for intermediate,ff in reverse[out]:
    for mask in allowed_masks(state,intermediate,18):
     value=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
     if value:functional[mask]+=rf*ff*value
  functional={m:v for m,v in functional.items() if v}
  unit_path=BASE/f'actual-image-curvature-fourform-grade10-h8-q2-dual-{inp}-{out}-unit.bin'
  first_path=BASE/f'actual-image-curvature-fourform-grade10-h8-q2-dual-{inp}-{out}-split.bin'
  second_path=BASE/f'actual-image-curvature-fourform-grade10-h8-q2-dual-{inp}-{out}-split-input.bin'
  formal_path=BASE/f'actual-image-curvature-fourform-grade10-h8-q2-dual-{inp}-{out}-formal.bin'
  write(unit_path,b'P06F14I1',functional)
  a=subprocess.run([str(EXE),str(unit_path),str(FORWARD),str(first_path),'8'],check=True,capture_output=True,text=True)
  split=read(first_path,b'P06F14O1')
  write(second_path,b'P06F14I1',split)
  b=subprocess.run([str(EXE),str(second_path),str(INVERSE),str(formal_path),'-1'],check=True,capture_output=True,text=True)
  formal=read(formal_path,b'P06F14O1')
  values={}
  for name,src in entries:
   numerator=sum(value*formal.get(mask,0) for mask,value in src.items())
   assert numerator%1024==0,(name,inp,out,numerator)
   values[name]=numerator//1024
  result.append({'input':inp,'output':out,'source_values':values,
                 'unit_dual_support':len(functional),'split_dual_support':len(split),
                 'formal_dual_support':len(formal),'first_run':a.stdout.strip(),
                 'second_run':b.stdout.strip()})
  paths.extend((unit_path,first_path,second_path,formal_path))
  print(inp,out,values,flush=True)
 receipt={'schema':'p06-grade10-h8-q2-two-additional-row-dual-target-v2','passed':True,
          'scope':'Exact three literal raw target rows for primitive q2 theta14 first-h8 sources. Full nine-column target, post-h6 projection, ambient h7 correction and selector separate.',
          'rows':result,
          'method':'Right-Q, full PBW reverse Fhat, dual exterior unit->N8 split->formal, divide by 2*2^9 for common A prime and forward rotor.',
          'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths}}
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
