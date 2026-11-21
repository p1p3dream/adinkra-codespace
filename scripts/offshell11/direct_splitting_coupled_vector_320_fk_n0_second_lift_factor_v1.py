#!/usr/bin/env python3
"""Factor-level radical-degree-two continuation test for the null-leg line."""
import sys,json,collections,itertools,struct,numpy as np,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
from fractions import Fraction as F
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as op
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as sf
import p06_grade24_h3_type768_highest_gate as sp
import p06_grade24_h3_type768_physical_source as ph
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/'
phase,_=sp.phase_adapter(sp.read_gamma());source1=json.load(open(b+'coupled_vector_320_source_scalar_n1_v1.json'))['basis']; coeff=[1,0,0,1,-21]
terms=collections.defaultdict(int)
for c,basis in zip(coeff,source1):
 for kind,axes,v,a,rad,z in basis:terms[(kind,tuple(axes),v,a,rad)]+=c*z
terms={k:v for k,v in terms.items() if v};assert len(terms)==5472
J0=np.array(struct.unpack_from('<2048q',ph.JOIN.read_bytes(),176)).reshape(32,32,2);J=J0[...,0]+1j*J0[...,1]
groups=collections.defaultdict(lambda:np.zeros(128,complex))
for (kind,axes,v,a,rad),coef in terms.items():
 for orth,ev in sf.exterior_numerators(kind,axes).items():
  for j,vv in ph.vector_numerators(v):
   if j>=8:continue
   for beta in range(16):
    z=J[16+beta,a]
    if z:groups[(kind,orth,rad)][j*16+beta]+=coef*ev*vv*phase[a]*phase[rad]*z*(8 if kind=='vector' else 1)
groups={k:v for k,v in groups.items() if np.any(v)};assert len(groups)==2736
h=json.load(open(b+'coupled_vector_320_radical_highest_k2_v1.json'))['irreps'];ell=[]
for hh in h:
 e={}
 for abc,z in hh['basis_support']:
  e[tuple(sorted(15-a for a in abc))]=-z
 ell.append(e)
assert ell==[{(12,15):1,(13,14):-1},{(14,15):-1}]
_,c,g,met,dual=op.frame();cache={};out=[np.zeros((11,32,128),complex) for _ in h]
for ix,((kind,axes,rad),vec) in enumerate(groups.items()):
 if (kind,axes) not in cache:
  if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
  else:
   raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
  cache[(kind,axes)],_=op.jet.project(raw,dual,met)
 for beta in range(16):
  new=15-beta
  if new==rad:continue
  pair=tuple(sorted((rad,new)));sign=-1 if new>rad else 1
  for block,e in enumerate(ell):
   if pair not in e:continue
   scalar=-phase[beta]*sign*e[pair]
   for axis,M in enumerate(cache[(kind,axes)]):
    if np.any(M[:,beta]):out[block][axis]+=scalar*np.outer(M[:,beta],vec)


assert len(cache)==171
assert [int(np.count_nonzero(y)) for y in out]==[1312,856]
target=json.load(open(b+'coupled_vector_320_even_factor_36_84_physical_v1.json'))['target']
factors=json.load(open(b+'coupled_vector_320_fk_degree2_factor_block_v1.json'))['blocks']
expected=[
 {'weight':[2,2,0,0],'coordinates':[192,0,1632,0,0,-216,0,0],
  'solution_numerator':[3,0,0,0,0],'solution_denominator':128},
 {'weight':[2,2,2,0],'coordinates':[100,0,-768,0,0,332,0,0],
  'solution_numerator':[0,8,0,0,-45,0,0,288],'solution_denominator':768},
]
channels=[]
for y,tb,fb,e in zip(out,target,factors,expected):
 assert tb['weight_doubled']==fb['weight_doubled']==e['weight']
 X=np.zeros((11*32*128,len(tb['lines'])),complex)
 for col,line in enumerate(tb['lines']):
  for axis,alpha,phys,re,im in line['records']:
   X[(axis*32+alpha)*128+phys,col]+=re+1j*im
 Y=y.reshape(-1)
 coord=np.array(e['coordinates'],dtype=complex)
 assert np.array_equal(Y,X@coord)
 assert np.array_equal(Y,np.rint(Y.real)+1j*np.rint(Y.imag))
 imag=np.array([[im for re,im in row] for row in fb['coefficient_numerators']],dtype=np.int64)
 assert all(re==0 for row in fb['coefficient_numerators'] for re,im in row)
 sol=np.array(e['solution_numerator'],dtype=np.int64)
 assert np.array_equal(imag@sol,
                       fb['coefficient_denominator']*e['solution_denominator']*coord.real.astype(np.int64))
 channels.append({'weight_doubled':e['weight'],
                  'target_highest_coordinates':e['coordinates'],
                  'contracted_target_nonzero_cells':int(np.count_nonzero(Y)),
                  'full_tensor_target_residual_nonzero_cells':0,
                  'active_factor_matrix_rank':fb['exact_coefficient_rank'],
                  'active_factor_image_solution_numerator':e['solution_numerator'],
                  'active_factor_image_solution_denominator':e['solution_denominator']})
OUT=Path(b)/'coupled_vector_320_fk_n0_second_lift_factor_v1.json'
inputs=[Path(b)/name for name in (
 'coupled_vector_320_source_scalar_n1_v1.json',
 'coupled_vector_320_even_factor_36_84_physical_v1.json',
 'coupled_vector_320_fk_degree2_factor_block_v1.json',
 'coupled_vector_320_radical_highest_k2_v1.json',
 'coupled_vector_320_fk_n0_full_first_lift_v1.json',
 'coupled_vector_320_fk_radical_charge_split_v1.json')]
inputs += [ph.JOIN,ph.PHYS,Path(__file__)]
report={'schema':'coupled-vector-320-fk-n0-second-lift-factor-v1',
        'passed':True,
        'degree_one_source_combination_numerator':coeff,
        'degree_one_source_combination_actual_factor':'-i/2304',
        'channels':channels,
        'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'boundary':'The radical-degree-two highest projections generated by the explicit degree-one correction lie in both degree-two active-factor images. This clears necessary factor-level second-lift gates. No full invariant degree-two source correction, DVR lift, physical readout, or irreducibility is certified.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
                  'coordinates':[x['target_highest_coordinates'] for x in channels]}))
