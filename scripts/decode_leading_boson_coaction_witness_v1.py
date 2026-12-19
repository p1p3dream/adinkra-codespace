#!/usr/bin/env python3
"""Decode saved device fractions and graph identifiers without solving on the host."""
import ctypes as c
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
class Basis(c.Structure):
    _fields_=[(n,c.c_uint) for n in ('bad','graphs','rank','gauge_rank','minor_bad','tail_bad','max_fourfold','max_sixfold','max_list','max_factor')]+[(n,c.c_ulonglong) for n in ('symmetry_checks','sample_checks','minor_checks')]+[('pivot_col',c.c_int*27),('pivot_row',c.c_int*27),('determinant',c.c_int)]
class Result(c.Structure):
    _fields_=[('bad',c.c_uint),('rank',c.c_uint*3),('augmented_rank',c.c_uint*3)]+[(n,c.c_uint) for n in ('pivot_bad','reconstruction_bad','residual_bad','extra_bad','mutation_detected','prime_count','numerator_bound_bits')]+[(n,c.c_ulonglong) for n in ('exact_checks','extra_checks')]+[('pivot_col',(c.c_int*27)*3),('pivot_row',(c.c_int*27)*3),('numerator',c.c_longlong*27),('denominator',c.c_longlong*27),('primes',c.c_int*256),('derivative_bad',c.c_uint),('normalization_bad',c.c_uint),('derivative_checks',c.c_ulonglong)]
sp=ROOT/'results/leading_boson_coaction_homotopy_v1/device.json.bin'
ss=sp.read_bytes();assert ss[:8]==b'BCACHOM1'
b=Basis.from_buffer_copy(ss[8:]);r=Result.from_buffer_copy(ss[8+c.sizeof(Basis):])
assert b.rank==27 and b.gauge_rank==27 and r.rank[:]==[27]*3
assert not any((r.bad,r.pivot_bad,r.reconstruction_bad,r.residual_bad,r.extra_bad,r.derivative_bad))
value={'equation_mod_pure_spinor_ideal':'4 partial_parameter Phi_B_leading = k(sum_j x_j G_j)', 'homotopy':'J_B0 = sum_j x_j G_j/4', 'gauge_graph_indices':list(b.pivot_col),'gauge_coefficients':[[r.numerator[j],r.denominator[j]] for j in range(27)], 'graph_catalog':'Graph[graph_count] follows the two result structs in device.json.bin; original producer defines tensor ranks, edges and type', 'certificate_primes':list(r.primes[:r.prime_count]), 'integer_bound_bits':r.numerator_bound_bits, 'payload_sha256':hashlib.sha256(ss).hexdigest(), 'remaining_homotopy_freedom_mod_k_exact':'Two spinor gauge homology channels in Hom(S tensor (Sym2 V plus Exterior3 V),S)', 'momentum_dependent_coaction_verified':False, 'explicit_ideal_generator_coefficients_exported':False, 'host_operation':'Binary decoding only; scientific arithmetic is device work'}
out=sp.parent/'rational_witness.json';encoded=json.dumps(value,indent=2)+'\n'
if out.exists() and out.read_text()!=encoded:raise ValueError('Refusing changed witness')
out.write_text(encoded);print('DECODED',c.sizeof(Basis),c.sizeof(Result),len(value['gauge_coefficients']))
