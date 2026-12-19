#!/usr/bin/env python3
"""Complete special-fibre degree-zero plus degree-one coupled scalar cancellation."""
import sys,json,collections,itertools,numpy as np,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as op
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as sf
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as br
import p06_grade24_h3_type768_highest_gate as sp
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/'
source=json.load(open(b+'coupled_vector_320_morita_source_scalar_n0_v1.json'))['basis'][1]
f=json.load(open(b+'coupled_vector_320_transverse_form_frame_join_v1.json'));n=np.array([[complex(*z) for z in row] for row in f['vector_inverse_numerator']]);W=br.wedge3(n);trip=list(itertools.combinations(range(9),3));ti={t:i for i,t in enumerate(trip)}
src=collections.defaultdict(complex)
for kind,axes,pk,pax,v in source:
 for ext,ev in sf.exterior_numerators(kind,tuple(axes)).items():
  for j,pv in enumerate(W[ti[tuple(pax)]]):
   if pv:src[(kind,ext,44+j)]+=v*ev*pv
src={k:v for k,v in src.items() if v};assert len(src)==168
_,c,g,met,dual=op.frame();cache={};phase,_=sp.phase_adapter(sp.read_gamma());out=collections.defaultdict(complex)
for (kind,axes,phys),v in src.items():
 if (kind,axes) not in cache:
  if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
  else:
   raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
  proj,_=op.jet.project(raw,dual,met);cache[(kind,axes)]=proj
 for axis,M in enumerate(cache[(kind,axes)]):
  for alpha in range(32):
   z=M[alpha,0]
   if z:out[(axis,alpha,phys)]+=v*(-phase[0])*z
out={k:z for k,z in out.items() if z};assert len(out)==924
import struct, p06_grade24_h3_type768_physical_source as ph
# n0 full radical1 residual, each beta maps to formal radical 15-beta
rows=16*11*32*128;Y=np.zeros(rows,dtype=complex)
for (kind,axes,phys),v in src.items():
 proj=cache[(kind,axes)]
 for axis,M in enumerate(proj):
  for beta in range(16):
   radical=15-beta
   for alpha in np.flatnonzero(M[:,beta]):
    Y[((radical*11+axis)*32+alpha)*128+phys]+=v*(-phase[beta])*M[alpha,beta]
assert np.count_nonzero(Y)==14784
# active physical derivative in corrected FK frame
active=json.load(open(b+'coupled_vector_320_active_derivative_128_to_even_v1.json'))
D0=np.zeros((16,128,128),complex)
for gen,s,t,re,im in active['entries']:D0[gen,s,t]+=re+1j*im
FK=str(ROOT/'results/constrained_construction_fock256_join_v1/normal.json.bin');R0=np.frombuffer(open(FK,'rb').read(),dtype='<i8',count=2048,offset=176).reshape(32,32,2);R=R0[...,0]+1j*R0[...,1];N=2*np.linalg.inv(R)
assert np.array_equal(N,np.rint(N.real)+1j*np.rint(N.imag))
assert np.array_equal(R@N,2*np.eye(32))
raws=np.array(struct.unpack_from('<2048i',ph.PHYS.read_bytes(),8)).reshape(32,32,2);raws=raws[...,0]+1j*raws[...,1];gg=np.array(sp.read_gamma());S=(gg[1]-gg[6])@raws
D=np.einsum('ab,jb,jsr->asr',S,N[16:,:],D0,optimize=True)
assert np.array_equal(D,np.rint(D.real)+1j*np.rint(D.imag))
J0=np.array(struct.unpack_from('<2048q',ph.JOIN.read_bytes(),176)).reshape(32,32,2);J=J0[...,0]+1j*J0[...,1]
source1=json.load(open(b+'coupled_vector_320_source_scalar_n1_v1.json'))['basis']
X=np.zeros((rows,5),complex)
for col,terms in enumerate(source1):
 groups=collections.defaultdict(lambda:np.zeros(128,complex))
 for kind,axes,v,a,rad,coef in terms:
  for orth,ev in sf.exterior_numerators(kind,tuple(axes)).items():
   for j,vv in ph.vector_numerators(v):
    if j>=8:continue
    for beta in range(16):
     z=J[16+beta,a]
     if z:groups[(kind,orth,rad)][j*16+beta]+=coef*ev*vv*phase[a]*phase[rad]*z*(8 if kind=='vector' else 1)
 groups={k:v for k,v in groups.items() if np.any(v)}

 for (kind,axes,rad),vec in groups.items():
  if (kind,axes) not in cache:
   if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
   else:
    raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
   cache[(kind,axes)],_=op.jet.project(raw,dual,met)
  eff=np.einsum('s,bsr->br',vec,D,optimize=True)
  for axis,M in enumerate(cache[(kind,axes)]):
   out=M@eff
   base=((rad*11+axis)*32)*128
   X[base:base+32*128,col]+=out.reshape(-1)


assert np.array_equal(X, np.rint(X.real)+1j*np.rint(X.imag))
assert np.array_equal(Y, np.rint(Y.real)+1j*np.rint(Y.imag))
num=np.array([1,0,0,1,-21],dtype=np.int64)
assert np.array_equal(1j*(X@num),2304*Y)
mutated=num.copy()
mutated[4]-=1
mutation_changed_cells=int(np.count_nonzero(1j*(X@mutated)-2304*Y))
assert mutation_changed_cells>0
OUT=Path(b)/'coupled_vector_320_fk_n0_full_first_lift_v1.json'
inputs=[Path(b)/name for name in (
 'coupled_vector_320_morita_source_scalar_n0_v1.json',
 'coupled_vector_320_source_scalar_n1_v1.json',
 'coupled_vector_320_transverse_form_frame_join_v1.json',
 'coupled_vector_320_active_derivative_128_to_even_v1.json',
 'coupled_vector_320_fk_n0_abstract_null_join_v1.json',
 'coupled_vector_320_fk_derivative_frame_v1.json',
 'coupled_vector_320_fk_radical_charge_split_v1.json')]
inputs += [Path(FK),ph.PHYS,ph.JOIN,Path(__file__)]
report={
 'schema':'coupled-vector-320-fk-n0-full-first-lift-v1',
 'passed':True,
 'degree_zero_source_line':'abstract null leg 10',
 'degree_one_correction_scalar_basis_numerator':[int(x) for x in num],
 'degree_one_correction_denominator':2304,
 'degree_one_correction_complex_factor':'-i',
 'exact_identity':'2304 * radical_degree1_residual + (-i) * active_image(basis0 + basis3 - 21*basis4) = 0',
 'degree_zero_source_physical_nonzero_terms':len(src),
 'degree_zero_radical_degree1_residual_nonzero_cells':int(np.count_nonzero(Y)),
 'degree_one_active_image_nonzero_cells':[int(np.count_nonzero(X[:,j])) for j in range(5)],
 'full_target_cells_checked':len(Y),
 'full_target_residual_nonzero_cells':0,
 'one_coefficient_mutation_changed_cells':mutation_changed_cells,
 'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
 'boundary':'Exact full special-fibre scalar cancellation through radical degree one for the pinned degree-zero null-leg-10 source. It does not establish a degree-two continuation, regular-DVR lift, nonzero F readout, physical off-shell closure, or irreducibility.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),'checked_cells':len(Y),'residual_nonzero':0}))
