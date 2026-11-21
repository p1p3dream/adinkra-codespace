#!/usr/bin/env python3
"""Full special-fibre degree-two scalar correction for the null-leg line."""
import sys,json,collections,itertools,struct,numpy as np,time,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as op
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as sf
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as br
import p06_grade24_h3_type768_highest_gate as sp
import p06_grade24_h3_type768_physical_source as ph
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/';phase,_=sp.phase_adapter(sp.read_gamma());t0=time.time()
# Source degree-one correction numerator, without its -i/2304 factor.
J0=np.array(struct.unpack_from('<2048q',ph.JOIN.read_bytes(),176)).reshape(32,32,2);J=J0[...,0]+1j*J0[...,1]
source1=json.load(open(b+'coupled_vector_320_source_scalar_n1_v1.json'))['basis'];terms=collections.defaultdict(int)
for c,basis in zip([1,0,0,1,-21],source1):
 for kind,axes,v,a,rad,z in basis:terms[(kind,tuple(axes),v,a,rad)]+=c*z
terms={k:v for k,v in terms.items() if v};g1=collections.defaultdict(lambda:np.zeros(128,complex))
for (kind,axes,v,a,rad),coef in terms.items():
 for orth,ex in sf.exterior_numerators(kind,axes).items():
  for j,vv in ph.vector_numerators(v):
   if j>=8:continue
   for beta in range(16):
    z=J[16+beta,a]
    if z:g1[(kind,orth,rad)][j*16+beta]+=coef*ex*vv*phase[a]*phase[rad]*z*(8 if kind=='vector' else 1)
g1={k:v for k,v in g1.items() if np.any(v)};assert len(g1)==2736
_,c,g,met,dual=op.frame();cache={};pairs=list(itertools.combinations(range(16),2));pairi={p:i for i,p in enumerate(pairs)}
def projected(kind,axes):
 key=(kind,axes)
 if key not in cache:
  if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
  else:
   raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
  cache[key],_=op.jet.project(raw,dual,met)
 return cache[key]
shape=(120,11,32,128);Z=np.zeros(shape,complex)
for i,((kind,axes,rad),vec) in enumerate(g1.items()):
 proj=projected(kind,axes)
 for beta in range(16):
  new=15-beta
  if new==rad:continue
  pair=tuple(sorted((rad,new)));sgn=-1 if new>rad else 1;fac=-phase[beta]*sgn
  for axis,M in enumerate(proj):
   for alpha in np.flatnonzero(M[:,beta]):Z[pairi[pair],axis,alpha,:]+=fac*M[alpha,beta]*vec
assert np.count_nonzero(Z)==174592 and len(cache)==171
# Corrected FK even-to-odd active derivative.
D0=np.zeros((16,128,128),complex)
for name,offset in [('coupled_vector_320_active_derivative_44_to_128_v1.json',0),('coupled_vector_320_active_derivative_84_to_128_v1.json',44)]:
 for gen,src,tgt,re,im in json.load(open(b+name))['entries']:D0[gen,src+offset,tgt]+=re+1j*im
FK=ROOT/'results/constrained_construction_fock256_join_v1/normal.json.bin';R0=np.frombuffer(FK.read_bytes(),dtype='<i8',count=2048,offset=176).reshape(32,32,2);R=R0[...,0]+1j*R0[...,1];N=2*np.linalg.inv(R)
raws=np.array(struct.unpack_from('<2048i',ph.PHYS.read_bytes(),8)).reshape(32,32,2);raws=raws[...,0]+1j*raws[...,1];gg=np.array(sp.read_gamma());S=(gg[1]-gg[6])@raws
D=np.einsum('ab,jb,jir->air',S,N[16:,:],D0,optimize=True)
f=json.load(open(b+'coupled_vector_320_transverse_form_frame_join_v1.json'));n=np.array([[complex(*z) for z in row] for row in f['vector_inverse_numerator']]);W=br.wedge3(n);trip=list(itertools.combinations(range(9),3));ti={t:i for i,t in enumerate(trip)};vp=list(itertools.combinations(range(9),2))
def even_options(pk,pax):
 if pk=='84':return [(44+j,z) for j,z in enumerate(W[ti[pax]]) if z]
 i,j=pax;M=2*np.outer(n[i],n[i]) if i==j else np.outer(n[i],n[j])+np.outer(n[j],n[i])
 return [(k,M[k,k]) for k in range(8) if M[k,k]]+[(8+k,M[a,b]) for k,(a,b) in enumerate(vp) if M[a,b]]
basis=json.load(open(b+'coupled_vector_320_fk_n0_degree2_scalar_correction_basis_v1.json'))
assert basis['passed']
Xs=[]
for B in (0,1):
 record=basis['blocks'][B];scalar=record['primitive_coefficients'];groups=collections.defaultdict(lambda:np.zeros(128,complex));t=time.time()
 for kind,axes,pk,pax,rad,val in scalar:
  axes=tuple(axes);pax=tuple(pax);rad=tuple(rad);formal=rad;rf=phase[rad[0]]*phase[rad[1]]
  scale=1 if (kind,pk)==('form','84') else 2 if (kind,pk)==('form','44') else 8 if pk=='84' else 16
  for ext,evv in sf.exterior_numerators(kind,axes).items():
   for phys,pv in even_options(pk,pax):groups[(kind,ext,formal)][phys]+=val*rf*scale*evv*pv
 groups={k:v for k,v in groups.items() if np.any(v)}
 assert len(groups)==(12416 if B==0 else 17904)
 X=np.zeros(shape,complex)
 for ix,((kind,axes,rad),vec) in enumerate(groups.items()):
  eff=np.einsum('s,bsr->br',vec,D,optimize=True)
  for axis,M in enumerate(projected(kind,axes)):
   X[pairi[rad],axis,:,:]+=M@eff

 assert np.count_nonzero(X)==(147968 if B==0 else 173824)
 Xs.append(X)

assert np.array_equal(N,np.rint(N.real)+1j*np.rint(N.imag))
assert np.array_equal(R@N,2*np.eye(32))
assert np.array_equal(D,np.rint(D.real)+1j*np.rint(D.imag))
assert all(np.array_equal(A,np.rint(A.real)+1j*np.rint(A.imag)) for A in [Z,*Xs])
assert np.array_equal(1536*Z+1j*(18*Xs[0]+Xs[1]),np.zeros(shape,complex))
mutation_changed=int(np.count_nonzero(1536*Z+1j*(19*Xs[0]+Xs[1])))
assert mutation_changed>0
# Source normalizations: degree one /64; degree two common numerator /128.
# Hence c1=-i/2304, c2_36=1/98304, c2_84=1/1769472.
# The normalized equation is exactly the same integer identity above.
OUT=Path(b)/'coupled_vector_320_fk_n0_full_second_lift_v1.json'
inputs=[Path(b)/name for name in (
 'coupled_vector_320_source_scalar_n1_v1.json',
 'coupled_vector_320_fk_n0_full_first_lift_v1.json',
 'coupled_vector_320_fk_n0_degree2_scalar_correction_basis_v1.json',
 'coupled_vector_320_fk_n0_second_lift_factor_v1.json',
 'coupled_vector_320_transverse_form_frame_join_v1.json',
 'coupled_vector_320_active_derivative_44_to_128_v1.json',
 'coupled_vector_320_active_derivative_84_to_128_v1.json',
 'coupled_vector_320_fk_radical_charge_split_v1.json')]
inputs += [FK,ph.PHYS,ph.JOIN,Path(__file__)]
report={'schema':'coupled-vector-320-fk-n0-full-second-lift-v1',
        'passed':True,
        'degree_zero_source_line':'abstract null leg 10',
        'degree_one_source_combination_numerator':[1,0,0,1,-21],
        'degree_one_source_combination_complex_factor':'-i/2304',
        'degree_two_scalar_source_blocks':[{'weight_doubled':[2,2,0,0],
                                            'primitive_basis_index':0,
                                            'coefficient':'1/98304'},
                                           {'weight_doubled':[2,2,2,0],
                                            'primitive_basis_index':1,
                                            'coefficient':'1/1769472'}],
        'exact_raw_numerator_identity':'1536 * degree1_radical2_residual + i * (18 * degree2_36_active_image + degree2_84_active_image) = 0',
        'degree_one_radical2_residual_nonzero_cells':int(np.count_nonzero(Z)),
        'degree_two_active_image_nonzero_cells':[int(np.count_nonzero(A)) for A in Xs],
        'full_target_cells_checked':int(np.prod(shape)),
        'full_target_residual_nonzero_cells':0,
        'one_coefficient_mutation_changed_cells':mutation_changed,
        'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'boundary':'Exact full special-fibre scalar cancellation through radical degree two for the pinned null-leg-10 source, using two explicit invariant degree-two correction vectors. Degree three, regular-DVR lift, F readout, physical off-shell closure, and irreducibility remain open.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
                  'checked_cells':int(np.prod(shape)),'residual_nonzero':0}))
