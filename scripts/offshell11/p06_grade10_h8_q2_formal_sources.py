#!/usr/bin/env python3
"""Exact common-parameter formal sources for three primitive q2 theta14 lines."""

import hashlib
import json
from pathlib import Path

from p06_grade12_q2_h7_formal_sources import read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json'
AUDIT=BASE/'actual-image-curvature-fourform-grade10-q2-theta14-source-independent-audit-v1.json'
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 source=json.loads(SOURCE.read_text());audit=json.loads(AUDIT.read_text())
 assert source['passed'] and audit['passed']
 entries=[]
 for item in source['entries']:
  payload=ROOT/item['payload']
  assert sha(payload)==item['payload_sha256']
  positive=reconstruct(read(payload),14,-1)
  for root in (2,1,0):positive=source_step(positive,root,False)
  formal=formal_from_theta(positive,14)
  assert formal and all(mask.bit_count()==18 for mask in formal)
  output=BASE/f"actual-image-curvature-fourform-grade10-h8-{item['name']}-formal.bin"
  write(output,formal)
  entries.append({'name':item['name'],'formal_degree':18,'first_radical_degree':8,
                  'payload':str(output.relative_to(ROOT)),'payload_sha256':sha(output),
                  'support':len(formal),'first_cell':list(min(formal.items())),
                  'source_payload_sha256':sha(payload)})
  print(item['name'],len(formal),flush=True)
 receipt={'schema':'p06-grade10-h8-q2-formal-sources-v1','passed':True,
          'scope':'Three primitive q2 theta14 CUDA-normalized sources lowered to common physical84 B and formal degree18. Target and correction separate.',
          'entries':entries,
          'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,AUDIT)}}
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
