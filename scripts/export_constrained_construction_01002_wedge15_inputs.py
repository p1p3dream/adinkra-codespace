#!/usr/bin/env python3
"""Repackage certified literal PBW records; no coefficient arithmetic."""
import json,struct,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_01002_wedge15_v1';out.mkdir(exist_ok=True)
p=root/'results/adynkra_11d_first_momentum_01001_from_01002_abstract.json';a=json.loads(p.read_text())
assert a['passed'] and a['kernel_dimension']==1 and len(a['domain_basis'])==427
records=[]
for i in range(1,6):
 f=root/f'results/adynkra_11d_first_momentum_01001_from_01002_copy{i}.json';d=json.loads(f.read_text());assert d['passed'] and d['primitive_domain_coefficients']==a['primitive_domain_coefficients'];records.append(f)
with (out/'words.bin').open('wb') as f:
 f.write(b'WEDG4271');f.write(struct.pack('<I',427))
 for e,c in zip(a['domain_basis'],a['primitive_domain_coefficients']):
  w=e['pbw_word_simple_roots'];assert len(w)<=15
  f.write(struct.pack('<II15iq',e['free_spinor_index'],len(w),*(w+[0]*(15-len(w))),c))
records+=[p,Path(__file__).resolve()]
(out/'word_bindings.json').write_text(json.dumps([{'path':str(p.relative_to(root)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in records],indent=2)+'\n')
