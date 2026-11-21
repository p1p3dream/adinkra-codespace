#!/usr/bin/env python3
"""Decode scalar repair coefficients calculated and verified on the device."""
import ctypes as c
import json
from pathlib import Path
root=Path(__file__).resolve().parent.parent
class Stats(c.Structure):
 _fields_=[('bad',c.c_uint),('ranks',c.c_uint*11),('controls',c.c_uint*2),('even_ranks',c.c_uint*11),('odd_ranks',c.c_uint*11),('raw_odd_nonzero',c.c_uint),('diagonal_checks',c.c_ulonglong),('subset_checks',c.c_ulonglong),('matrix_checks',c.c_ulonglong),('table',(c.c_longlong*4)*17),('coeff_num',(c.c_longlong*4)*4),('coeff_den',(c.c_longlong*4)*4),('diag_num',(c.c_longlong*17)*4),('diag_den',(c.c_longlong*17)*4)]
p=root/'results/graviton_scalar_repair_rank_v2/device.json.bin';data=p.read_bytes();offset=8+11*65536*4
assert data[:8]==b'GRAVSCR1' and len(data)==offset+c.sizeof(Stats)
r=Stats.from_buffer_copy(data[offset:]);assert not r.bad and not r.raw_odd_nonzero
value={'host_operation':'Decode device-computed rational coefficients without recomputing scientific arithmetic','profiles':[{'retained_absolute_odd_charge':1+2*i,'coefficients':[{'theta_degree':20+4*j,'numerator':r.coeff_num[i][j],'denominator':r.coeff_den[i][j]} for j in range(4)],'diagonal':[{'charge':q-8,'numerator':r.diag_num[i][q],'denominator':r.diag_den[i][q]} for q in range(17)],'scalar_ray_modular_rank':r.ranks[3+2*i],'scalar_ray_even_modular_rank':r.even_ranks[3+2*i],'scalar_ray_odd_modular_rank':r.odd_ranks[3+2*i]} for i in range(4)]}
output=p.parent/'decoded_profiles.json';encoded=json.dumps(value,indent=2)+'\n'
if output.exists() and output.read_text()!=encoded:raise ValueError('Refusing changed decode')
output.write_text(encoded)
for p in value['profiles']:print(json.dumps({k:v for k,v in p.items() if k!='diagonal'}))
