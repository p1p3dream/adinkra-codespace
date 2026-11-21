#!/usr/bin/env python3
"""Repackage two certified literal Clebsch realizations without arithmetic."""
import hashlib,json,struct
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_01002_11001_survivors_v1';out.mkdir(exist_ok=True)
paths=['results/adynkra_11d_second_momentum_full_maps/abstract_11001_from_01002.json','results/eleven_dimensional_level18_embedded/abstract_11001_from_01002.json']
for p,name in zip(paths,['words12.bin','words18.bin']):
 raw=json.loads((root/p).read_text());a=raw.get('certificate',raw);assert raw['passed'] and a['passed'] and a['kernel_dimension']==1 and len(a['domain_basis'])==80
 with (out/name).open('wb') as f:
  f.write(b'WEDG0801');f.write(struct.pack('<I',80))
  for e,c in zip(a['domain_basis'],a['primitive_domain_coefficients']):
   w=e['pbw_word_simple_roots'];assert len(w)<=15
   f.write(struct.pack('<II15iq',e['free_spinor_index'],len(w),*(w+[0]*(15-len(w))),c))
paths+=[str(Path(__file__).resolve().relative_to(root))]
(out/'word_bindings.json').write_text(json.dumps([{'path':p,'sha256':hashlib.sha256((root/p).read_bytes()).hexdigest()} for p in paths],indent=2)+'\n')
