#!/usr/bin/env python3
"""Versioned h6 binder with independent complete ambient row replays."""

import hashlib
import json
from pathlib import Path


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
NAMES=[
 'actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v1.json',
 'actual-image-curvature-fourform-grade10-h6-n5-first-full-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-h6-n5-second-full-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-h6-n5-third-full-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-h6-n5-unrestricted-controls-independent-v1.json',
 'actual-image-curvature-fourform-grade10-h6-lower-n3-n1-independent-binder-v1.json',
]
OUT=BASE/'actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 files=[BASE/x for x in NAMES]
 ds=[json.loads(p.read_text()) for p in files]
 assert all(d['passed'] for d in ds)
 prior=ds[0]
 rows=[(54817,26898),(6169,5739),(46241,27058)]
 expected=[9560,18681,18681,35808,103949]
 assert prior['selected_rows']==[list(x) for x in rows]
 for d,row in zip(ds[1:4],rows):
  e=d['entries']
  assert len(e)==5
  assert [v['raw_target_weight_columns'] for v in e]==expected
  assert all(v['all_rows_zero'] and v['unit_input_output']==list(row) for v in e)
 receipt={
  'schema':'p06-grade10-full38-h6-three-row-necessary-binder-v2',
  'passed':True,
  'scope':prior['scope'],
  'ambient_h5_correction':prior['ambient_h5_correction'],
  'selected_rows':prior['selected_rows'],
  'N5_raw_weight_columns_per_row':sum(expected),
  'N3_raw_weight_columns_per_row':prior['N3_raw_weight_columns_per_row'],
  'N1_raw_weight_columns_per_row':prior['N1_raw_weight_columns_per_row'],
  'branches':prior['branches'],
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
 }
 assert all(receipt['branches'][s]['necessary_remaining_dimension']==22 for s in ('plus','minus'))
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
