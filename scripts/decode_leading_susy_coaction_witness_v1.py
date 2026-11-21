#!/usr/bin/env python3
"""Decode saved device fractions and graph identifiers without solving on the host."""
import ctypes as c
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
class Basis(c.Structure):
    _fields_=[(n,c.c_uint) for n in ('bad','graphs','rank','gauge_rank','minor_bad','tail_bad','max_fourfold','max_sixfold','max_list','max_factor')]+[(n,c.c_ulonglong) for n in ('symmetry_checks','sample_checks','minor_checks')]+[('pivot_col',c.c_int*82),('pivot_row',c.c_int*82),('determinant',c.c_int)]
class Result(c.Structure):
    _fields_=[('bad',c.c_uint),('rank',c.c_uint*3),('augmented_rank',c.c_uint*3)]+[(n,c.c_uint) for n in ('pivot_bad','reconstruction_bad','residual_bad','extra_bad','mutation_detected','prime_count','numerator_bound_bits')]+[(n,c.c_ulonglong) for n in ('exact_checks','extra_checks')]+[('pivot_col',(c.c_int*82)*3),('pivot_row',(c.c_int*82)*3),('numerator',c.c_longlong*82),('denominator',c.c_longlong*82),('primes',c.c_int*256),('derivative_bad',c.c_uint),('normalization_bad',c.c_uint),('derivative_checks',c.c_ulonglong)]
bp=ROOT/'results/leading_susy_closed_space_basis_v2/device.json.bin'
sp=ROOT/'results/leading_susy_coaction_solve_v1/device.json.bin'
bb=bp.read_bytes();ss=sp.read_bytes()
assert bb[:8]==b'COACBAS1' and ss[:8]==b'COACSOL1'
b=Basis.from_buffer_copy(bb[8:]);r=Result.from_buffer_copy(ss[8:])
assert b.rank==82 and b.gauge_rank==78 and r.rank[:]==[82]*3
assert not any((r.bad,r.pivot_bad,r.reconstruction_bad,r.residual_bad,r.extra_bad,r.derivative_bad,r.normalization_bad))
assert [(r.numerator[j],r.denominator[j]) for j in range(78,82)]==[(15,1),(0,1),(60,1),(0,1)]
value={'equation_mod_pure_spinor_ideal':'16 partial_parameter U_shape - 15 Hcol - 60 Acol = k(sum_j g_j G_j)', 'column_definitions':{'Hcol':'4 Phi_h BF_h','Acol':'Phi_A BF_A','gauge_columns':'Graph tensors before k, indexed in the closed-basis graph catalog'},'gauge_graph_indices':list(b.pivot_col[:78]),'gauge_coefficients':[[r.numerator[j],r.denominator[j]] for j in range(78)],'physical_coefficients':[[r.numerator[j],r.denominator[j]] for j in range(78,82)],'composed_homotopy':'partial_parameter Phi_psi - Phi_B BF_parameter = k(sum_j g_j G_j/60 - partial_parameter Lambda_psi) mod I','previous_homotopy':'105 Lambda_psi = sum of gauge coefficients in results/leading_source_global_comparison_v1/rational_witness.json','certificate_primes':list(r.primes[:r.prime_count]),'integer_bound_bits':r.numerator_bound_bits,'basis_payload_sha256':hashlib.sha256(bb).hexdigest(),'solve_payload_sha256':hashlib.sha256(ss).hexdigest(),'explicit_ideal_generator_coefficients_exported':False,'host_operation':'Binary decoding only; fractions, ranks and exact checks were computed on the device'}
out=sp.parent/'rational_witness.json';encoded=json.dumps(value,indent=2)+'\n'
if out.exists() and out.read_text()!=encoded:raise ValueError('Refusing changed witness')
out.write_text(encoded)
print('DECODED',c.sizeof(Basis),c.sizeof(Result),value['physical_coefficients'])
