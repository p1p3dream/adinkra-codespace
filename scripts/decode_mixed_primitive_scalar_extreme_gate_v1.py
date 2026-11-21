#!/usr/bin/env python3
"""Decode the compact device-produced extreme-sector witness."""
import ctypes as c
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
class Result(c.Structure):
    _fields_=[(n,c.c_uint) for n in ('bad','odd_row_bad','odd_column_bad','anticommutator_bad','extreme_bad')]+[('counts',c.c_uint*17),('extreme',c.c_uint*2),('rational_integrality_obstruction',c.c_uint),('checks',c.c_ulonglong),('cross',c.c_longlong*2)]+[(n,c.c_longlong) for n in ('product','bzero','bextreme','numerator','denominator')]
p=ROOT/'results/mixed_primitive_scalar_extreme_gate_v1/device.json.bin';b=p.read_bytes();assert b[:8]==b'MIXEXT01' and len(b)==8+c.sizeof(Result)
r=Result.from_buffer_copy(b[8:]);assert not any((r.bad,r.odd_row_bad,r.odd_column_bad,r.anticommutator_bad,r.extreme_bad))
v={'matrix_integer_content':256,'q_values':list(range(-8,9)),'q_multiplicities':list(r.counts),'q_minus_eight_row':r.extreme[0],'q_plus_eight_row':r.extreme[1],'off_diagonal_entries':list(r.cross),'extreme_square':r.product,'B_zero':r.bzero,'B_sixty_four':r.bextreme,'forced_qzero_squared_eigenvalue':[r.numerator,r.denominator],'matrix_checks':r.checks,'host_operation':'Binary decoding only; matrix checks and reduced rational value were computed on device'}
out=p.parent/'compact_witness.json';encoded=json.dumps(v,indent=2)+'\n'
if out.exists() and out.read_text()!=encoded:raise ValueError('Refusing a changed witness')
out.write_text(encoded);print('DECODED',c.sizeof(Result),v['forced_qzero_squared_eigenvalue'])
