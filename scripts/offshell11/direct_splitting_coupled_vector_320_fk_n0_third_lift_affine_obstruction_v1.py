#!/usr/bin/env python3
"""Exact affine third-lift obstruction for the pinned degree-zero null-leg scalar."""
import sys,json,collections,itertools,numpy as np,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
from fractions import Fraction as F
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as op
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as sf
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as br
import p06_grade24_h3_type768_highest_gate as sp
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/';phase,_=sp.phase_adapter(sp.read_gamma())
cor=json.load(open(b+'coupled_vector_320_fk_n0_degree2_scalar_correction_basis_v1.json'))['blocks'];ker=json.load(open(b+'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json'))['blocks'];f=json.load(open(b+'coupled_vector_320_transverse_form_frame_join_v1.json'));n=np.array([[complex(*z) for z in row] for row in f['vector_inverse_numerator']]);W=br.wedge3(n);trip=list(itertools.combinations(range(9),3));ti={t:i for i,t in enumerate(trip)};vp=list(itertools.combinations(range(9),2))
def even_options(pk,pax):
 if pk=='84':return [(44+j,z) for j,z in enumerate(W[ti[pax]]) if z]
 i,j=pax;M=2*np.outer(n[i],n[i]) if i==j else np.outer(n[i],n[j])+np.outer(n[j],n[i])
 return [(k,M[k,k]) for k in range(8) if M[k,k]]+[(8+k,M[a,b]) for k,(a,b) in enumerate(vp) if M[a,b]]
h=json.load(open(b+'coupled_vector_320_radical_highest_k3_v1.json'))['irreps'];ell=[]
for hh in h:
 e={}
 for abc,z in hh['basis_support']:e[tuple(sorted(15-a for a in abc))]=-z
 ell.append(e)
_,c,g,met,dual=op.frame();cache={}
def projected(kind,axes):
 key=(kind,axes)
 if key not in cache:
  if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
  else:
   raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
  cache[key],_=op.jet.project(raw,dual,met)
 return cache[key]
t=json.load(open(b+'coupled_vector_320_odd_factor_degree3_physical_v1.json'))['target'];tb=[];selected=[]
for block in t:
 X=np.zeros((11*32*128,len(block['lines'])),complex)
 for col,line in enumerate(block['lines']):
  for axis,alpha,phys,re,im in line['records']:X[(axis*32+alpha)*128+phys,col]+=re+1j*im
 rows=[];rank=0
 for row in range(X.shape[0]):
  if not np.any(X[row]):continue
  r=np.linalg.matrix_rank(X[rows+[row]])
  if r>rank:rows.append(row);rank=r
  if rank==X.shape[1]:break
 assert rank==X.shape[1]
 tb.append(X);selected.append(rows)
def project(spec):
 groups=collections.defaultdict(lambda:np.zeros(128,complex))
 for block,mult in spec:
  for kind,axes,pk,pax,rad,val in block['primitive_coefficients']:
   axes=tuple(axes);pax=tuple(pax);rad=tuple(rad);rf=phase[rad[0]]*phase[rad[1]]
   scale=1 if (kind,pk)==('form','84') else 2 if (kind,pk)==('form','44') else 8 if pk=='84' else 16
   for ext,ev in sf.exterior_numerators(kind,axes).items():
    for phys,pv in even_options(pk,pax):groups[(kind,ext,rad)][phys]+=mult*val*rf*scale*ev*pv
 groups={k:v for k,v in groups.items() if np.any(v)};out=[np.zeros((11,32,128),complex) for _ in h]
 for (kind,axes,rad),vec in groups.items():
  for beta in range(16):
   new=15-beta
   if new in rad:continue
   triple=tuple(sorted((*rad,new)));sgn=(-1)**sum(new>x for x in rad)
   for B,e in enumerate(ell):
    if triple not in e:continue
    scalar=-phase[beta]*sgn*e[triple]
    for axis,M in enumerate(projected(kind,axes)):
     if np.any(M[:,beta]):out[B][axis]+=scalar*np.outer(M[:,beta],vec)
 coords=[];dens=[]
 for B,(y,X,rows) in enumerate(zip(out,tb,selected)):
  Y=y.reshape(-1);co=np.linalg.solve(X[rows],Y[rows]);from math import lcm
  rats=[(F(float(z.real)).limit_denominator(1<<20),F(float(z.imag)).limit_denominator(1<<20)) for z in co]
  den=lcm(*(r.denominator for r,i in rats),*(i.denominator for r,i in rats));num=np.array([complex(int(r*den),int(i*den)) for r,i in rats])
  assert np.array_equal(X@num,den*Y)
  coords.append([int(z.real) for z in num]);dens.append(den);assert all(z.imag==0 for z in num)
 common=lcm(*dens);coords=[[v*(common//den) for v in vec] for vec,den in zip(coords,dens)]
 return len(groups),[int(np.count_nonzero(y)) for y in out],coords,common
cases=[[(cor[0],18),(cor[1],1)]]+[[(z,1)] for z in ker]
results=[project(spec) for spec in cases]
factors=json.load(open(b+'coupled_vector_320_fk_degree3_factor_block_v1.json'))['blocks'];A=[]
for B,block in enumerate(factors):
 m=[[im for re,im in row] for row in block['coefficient_numerators']];A.append(m)
# Independent source columns in each active-factor channel, plus the three shared
# degree-two homogeneous correction columns.
M=[];y=[]
for B in range(2):
 for r,row in enumerate(A[B]):
  left=row+[0]*len(A[1][0]) if B==0 else [0]*len(A[0][0])+row
  M.append(left+[results[k][2][B][r] for k in (1,2,3)])
  y.append(results[0][2][B][r])
def rank(matrix):
 a=[[F(z) for z in row] for row in matrix];r=0
 for j in range(len(a[0])):
  k=next((k for k in range(r,len(a)) if a[k][j]),None)
  if k is None:continue
  a[r],a[k]=a[k],a[r];v=a[r][j];a[r]=[z/v for z in a[r]]
  for k in range(len(a)):
   if k!=r and a[k][j]:
    v=a[k][j];a[k]=[z-v*w for z,w in zip(a[k],a[r])]
  r+=1
  if r==len(a):break
 return r
assert len(M)==24 and len(M[0])==22
assert rank(M)==18 and rank([row+[v] for row,v in zip(M,y)])==19
assert all(z==0 for z in M[6]) and y[6]==9504
assert all(z==0 for z in M[7]) and y[7]==22176
assert all(z==0 for z in M[20]) and y[20]==-12672
assert [r[3] for r in results]==[1,1,1,1]
OUT=Path(b)/'coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json'
inputs=[Path(b)/name for name in (
 'coupled_vector_320_fk_n0_full_second_lift_v1.json',
 'coupled_vector_320_fk_n0_degree2_scalar_correction_basis_v1.json',
 'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json',
 'coupled_vector_320_radical_highest_k3_v1.json',
 'coupled_vector_320_odd_factor_degree3_physical_v1.json',
 'coupled_vector_320_fk_degree3_factor_block_v1.json',
 'coupled_vector_320_fk_even_kernel_normalization_v1.json',
 'coupled_vector_320_fk_radical_charge_split_v1.json',
 'coupled_vector_320_transverse_form_frame_join_v1.json')]
inputs += [Path(sf.__file__),Path(op.__file__),Path(__file__)]
report={'schema':'coupled-vector-320-fk-n0-third-lift-affine-obstruction-v1',
        'passed':True,
        'baseline_degree_two_source_coefficients':[18,1],
        'degree_two_homogeneous_kernel_basis_count':3,
        'cases':[{'name':name,'physical_source_groups':r[0],
                  'highest_projection_nonzero_cells':r[1],
                  'highest_projection_coordinates':r[2],
                  'highest_coordinate_denominator':r[3]}
                 for name,r in zip(['baseline','kernel_36','kernel_84_a','kernel_84_b'],results)],
        'joint_active_plus_homogeneous_matrix_shape':[24,22],
        'joint_active_plus_homogeneous_exact_rank':18,
        'joint_augmented_exact_rank':19,
        'single_row_separators':[{'target_type':'128','coordinate_row':6,
                                  'all_22_source_entries_zero':True,'baseline_value':9504},
                                 {'target_type':'128','coordinate_row':7,
                                  'all_22_source_entries_zero':True,'baseline_value':22176},
                                 {'target_type':'432','coordinate_row':6,
                                  'all_22_source_entries_zero':True,'baseline_value':-12672}],
        'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'boundary':'The pinned degree-zero null-leg-10 scalar and its unique degree-one correction admit no radical-degree-three continuation under the fixed coupled special-fibre map, even after all three homogeneous degree-two scalar shifts and arbitrary degree-three scalar corrections. This is a scoped special-fibre obstruction, not a no-go for every source, a regular-DVR theorem, a physical-head result, or irreducibility.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
                  'joint_ranks':[18,19],'separators':[9504,22176,-12672]}))
