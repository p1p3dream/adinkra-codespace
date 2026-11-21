#!/usr/bin/env python3
"""Copy already certified Clebsch records into literal GPU input packets."""
import hashlib,json,struct
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_20010_extension_inputs_v1';out.mkdir(exist_ok=True)
paths=[('11001_12','results/adynkra_11d_second_momentum_full_maps/abstract_11001_from_20010.json',80),('11001_18','results/eleven_dimensional_level18_embedded/abstract_11001_from_20010.json',80),('30001','results/adynkra_11d_second_momentum_30001_checkpoints/abstract_30001_from_20010.json',26)]
records=[]
for name,p,n in paths:
 raw=json.loads((root/p).read_text());a=raw.get('certificate',raw)
 assert raw['passed'] and a['passed'] and a['kernel_dimension']==1 and len(a['domain_basis'])==n
 packet=b'EX200101'+struct.pack('<I',n)
 for term,c in zip(a['domain_basis'],a['primitive_domain_coefficients']):
  w=term['pbw_word_simple_roots'];assert len(w)<=15
  packet+=struct.pack('<II15iq',term['free_spinor_index'],len(w),*(w+[0]*(15-len(w))),c)
 target=out/(name+'.bin')
 if target.exists():assert target.read_bytes()==packet
 else:target.write_bytes(packet)
 records.append({'path':p,'sha256':hashlib.sha256((root/p).read_bytes()).hexdigest()})
records.append({'path':str(Path(__file__).resolve().relative_to(root)),'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
(out/'bindings.json').write_text(json.dumps(records,indent=2)+'\n')
