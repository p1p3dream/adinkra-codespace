#!/usr/bin/env python3
"""Decode device-computed representation channels without recomputing characters."""
import ctypes as c
import json
from pathlib import Path
root=Path(__file__).resolve().parent.parent
class Result(c.Structure):
 _fields_=[('bad',c.c_uint),('dp_checks',c.c_ulonglong),('source_checks',c.c_ulonglong),('source_dimensions',c.c_ulonglong*9),('sym_dimensions',c.c_ulonglong*9),('repair_dimensions',c.c_ulonglong*9),('representation_dimensions',c.c_ulonglong*30),('source_multiplicity',(c.c_longlong*30)*9),('exterior_multiplicity',(c.c_longlong*30)*9)]
p=root/'results/graviton_homogeneous_repair_inventory_v1/device.json.bin';data=p.read_bytes();assert data[:8]==b'GRAVREP1' and len(data)==8+c.sizeof(Result)
r=Result.from_buffer_copy(data[8:]);assert not r.bad
labels=[(a,b,0,0,0) for a in range(11) for b in range(min(a,2)+1)]
stages=[]
for k in range(9):
 channels=[]
 for i,label in enumerate(labels):
  if r.source_multiplicity[k][i] and r.exterior_multiplicity[k][i]:
   channels.append({'orthogonal_highest_weight':label,'irrep_dimension':r.representation_dimensions[i],'source_multiplicity':r.source_multiplicity[k][i],'exterior_multiplicity':r.exterior_multiplicity[k][i]})
 stages.append({'momentum_degree':k,'theta_degree':16+2*k,'source_dimension':r.source_dimensions[k],'map_dimension':r.repair_dimensions[k],'channels':channels})
v={'host_operation':'Binary decoding of device-computed dimensions and multiplicities only','stages':stages}
out=p.parent/'compact_channels.json';encoded=json.dumps(v,indent=2)+'\n'
if out.exists() and out.read_text()!=encoded:raise ValueError('Refusing changed decoded witness')
out.write_text(encoded)
for s in stages:print(json.dumps(s))
