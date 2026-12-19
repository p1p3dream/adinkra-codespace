#!/usr/bin/env python3
"""Immutable formal common-parameter cache for the 21 h12 source blocks."""
import hashlib,json
from pathlib import Path
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade14_h8_q1_dual_target_probe import write
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'docs/11d-offshell-work/P06';M=BASE/'actual-image-curvature-fourform-grade10-full38-source-manifest.json';H=BASE/'actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json';OUT=BASE/'actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 manifest,heights=json.loads(M.read_text()),json.loads(H.read_text());assert manifest['passed'] and heights['passed'];entries=[]
 for block in heights['h12_candidate_blocks']:
  index=block['source_index'];item=manifest['ordered_columns'][index];formal=formal_source(item);p=BASE/f'actual-image-curvature-fourform-grade10-h12-index{index:02d}-common-formal-v1.bin';write(p,b'P06F14I1',formal);entries.append({'index':index,'name':item['name'],'formal_degree':item['formal_degree'],'radical_degree':block['radical_degree'],'formal_support':len(formal),'path':str(p.relative_to(ROOT)),'sha256':sha(p)});print(index,len(formal),flush=True)
 receipt={'schema':'p06-grade10-h12-common-formal-cache-v1','passed':True,'entries':entries,'input_sha256':{str(M.relative_to(ROOT)):sha(M),str(H.relative_to(ROOT)):sha(H)},'scope':'Byte-exact common-parameter formal source cache for all21 h12 candidate channels. This is source typing only, not target, ambient correction or selector.'};OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
