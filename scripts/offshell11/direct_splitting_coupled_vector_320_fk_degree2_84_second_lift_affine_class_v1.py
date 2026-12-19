#!/usr/bin/env python3
"""Exact affine second-lift factor classification of the two 84 leaders."""
import sys,json,gzip,collections,itertools,struct,time,numpy as np,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
from fractions import Fraction as F
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as op
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as sf
import p06_grade24_h3_type768_highest_gate as sp
import p06_grade24_h3_type768_physical_source as ph
b=str(ROOT/'results/direct_splitting_fourform330_d1_20261031')+'/';t0=time.time();phase,_=sp.phase_adapter(sp.read_gamma());payload=json.loads(gzip.decompress(open(b+'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json.gz','rb').read()));kernel=json.loads(gzip.decompress(open(b+'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json.gz','rb').read()));h=json.load(open(b+'coupled_vector_320_radical_highest_k4_v1.json'))['irreps'];target=json.load(open(b+'coupled_vector_320_even_factor_degree4_physical_v1.json'))['target'];factors=json.load(open(b+'coupled_vector_320_fk_degree4_factor_block_v1.json'))['blocks']
ells=[]
for hh in h:ells.append({tuple(sorted(15-a for a in q)):z for q,z in hh['basis_support']})
# Only triples contained in a partner highest quadruple can contribute.
relevant=set()
for e in ells:
 for quad in e:
  relevant.update(itertools.combinations(quad,3))
J0=np.array(struct.unpack_from('<2048q',ph.JOIN.read_bytes(),176)).reshape(32,32,2);J=J0[...,0]+1j*J0[...,1]
spinopts={a:[(s,phase[a]*J[16+s,a]) for s in range(16) if J[16+s,a]] for a in range(16)}
vecopts={v:[(j,z) for j,z in ph.vector_numerators(v) if j<8] for v in range(9)}
_,c,g,met,dual=op.frame();cache={}
def projected(kind,axes):
 key=(kind,axes)
 if key not in cache:
  if kind=='form':_,raw=op.jet.matrices(g,c,met,axes)
  else:
   raw=[np.zeros((32,32),complex) for _ in range(11)];raw[axes[0]]=c.astype(complex)
  cache[key],_=op.jet.project(raw,dual,met)
 return cache[key]
# Target factor highest matrices and independent exact-coordinate rows.
T=[];rows=[]
for tb in target:
 X=np.zeros((11*32*128,len(tb['lines'])),complex)
 for col,line in enumerate(tb['lines']):
  for axis,alpha,phys,re,im in line['records']:X[(axis*32+alpha)*128+phys,col]+=re+1j*im
 sel=[];rank=0
 for row in range(X.shape[0]):
  if not np.any(X[row]):continue
  r=np.linalg.matrix_rank(X[sel+[row]])
  if r>rank:sel.append(row);rank=r
  if rank==X.shape[1]:break
 T.append(X);rows.append(sel)
from math import lcm
cases=[(x['leading_case'],x['blocks'],[2,1] if i==0 else [1,1]) for i,x in enumerate(payload['cases'])]+[(name,[block],[1]) for name,block in zip(['kernel128','kernel432'],kernel['blocks'])]
all_coords=[]
for CASE,(name,blocks,mult) in enumerate(cases):
 abstract=collections.defaultdict(int)
 for m,block in zip(mult,blocks):
  for kind,axes,v,a,rad,z in block['primitive_coefficients']:
   if tuple(rad) in relevant:abstract[(kind,tuple(axes),v,a,tuple(rad))]+=m*z
 abstract={k:v for k,v in abstract.items() if v};assert len(abstract)>0
 groups=[collections.defaultdict(lambda:np.zeros(128,complex)) for _ in h]
 extcache={}
 for (kind,axes,v,a,rad),z in abstract.items():
  if (kind,axes) not in extcache:extcache[(kind,axes)]=sf.exterior_numerators(kind,axes)
  rf=phase[rad[0]]*phase[rad[1]]*phase[rad[2]]
  for beta in range(16):
   new=15-beta
   if new in rad:continue
   quad=tuple(sorted((*rad,new)));sign=(-1)**sum(new>x for x in rad)
   for B,e in enumerate(ells):
    if quad not in e:continue
    c0=z*rf*(-phase[beta])*sign*e[quad]*(8 if kind=='vector' else 1)
    for ext,ev in extcache[(kind,axes)].items():
     vec=groups[B][(kind,ext,beta)]
     for j,vv in vecopts[v]:
      for s,ss in spinopts[a]:vec[j*16+s]+=c0*ev*vv*ss
 assert len(groups)==5
 projections=[]
 for B,group in enumerate(groups):
  y=np.zeros((11,32,128),complex)
  for (kind,axes,beta),vec in group.items():
   if not np.any(vec):continue
   for axis,M in enumerate(projected(kind,axes)):
    if np.any(M[:,beta]):y[axis]+=np.outer(M[:,beta],vec)
  Y=y.reshape(-1);X=T[B];sel=rows[B];co=np.linalg.solve(X[sel],Y[sel]);rats=[(F(float(z.real)).limit_denominator(1<<20),F(float(z.imag)).limit_denominator(1<<20)) for z in co];den=lcm(*(r.denominator for r,i in rats),*(i.denominator for r,i in rats));num=np.array([complex(int(r*den),int(i*den)) for r,i in rats]);res=den*Y-X@num
  assert np.array_equal(res,np.zeros_like(res)) and den==1
  projections.append((num,den))

 common=lcm(*(den for num,den in projections))
 coords=[[int(z.real)*(common//den) for z in num] for num,den in projections]
 assert all(all(z.imag==0 for z in num) for num,den in projections)
 all_coords.append((name,coords,common))
 assert common==1

from fractions import Fraction as F
A=[]
for B,block in enumerate(factors):
 for row in block['coefficient_numerators']:
  assert all(re==0 for re,im in row)
  A.append(([0]*sum(f['source_columns'] for f in factors[:B]))+[im for re,im in row]+([0]*sum(f['source_columns'] for f in factors[B+1:])))
def rank(a):
 a=[[F(z) for z in row] for row in a];r=0
 for j in range(len(a[0])):
  k=next((k for k in range(r,len(a)) if a[k][j]),None)
  if k is None:continue
  a[r],a[k]=a[k],a[r];v=a[r][j];a[r]=[z/v for z in a[r]]
  for k in range(r+1,len(a)):
   if a[k][j]:
    v=a[k][j];a[k]=[z-v*w for z,w in zip(a[k],a[r])]
  r+=1
 return r
flat=lambda C:[z for block in C for z in block]
U=[flat(x[1]) for x in all_coords[2:]];M=[row+[u[i] for u in U] for i,row in enumerate(A)]

assert len(all_coords)==4 and len(M)==32 and len(M[0])==27
assert rank(A)==21 and rank(M)==22
y0=flat(all_coords[0][1]);y1=flat(all_coords[1][1])
assert rank([row+[v] for row,v in zip(M,y0)])==23
assert rank([row+[v] for row,v in zip(M,y1)])==23
assert rank([row+[a,b] for row,a,b in zip(M,y0,y1)])==23
assert rank([row+[4*a-21*b] for row,a,b in zip(M,y0,y1)])==22
separator=[46,0,1]+[0]*29
assert len(separator)==32
assert all(sum(separator[i]*M[i][j] for i in range(32))==0 for j in range(27))
assert sum(separator[i]*y0[i] for i in range(32))==-266112
assert sum(separator[i]*y1[i] for i in range(32))==-50688
assert 4*(-266112)-21*(-50688)==0
OUT=Path(b)/'coupled_vector_320_fk_degree2_84_second_lift_affine_class_v1.json'
inputs=[Path(b)/name for name in (
 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json.gz',
 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json',
 'coupled_vector_320_fk_degree2_84_first_lift_by_highest_v1.json',
 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json.gz',
 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json',
 'coupled_vector_320_radical_highest_k4_v1.json',
 'coupled_vector_320_even_factor_degree4_physical_v1.json',
 'coupled_vector_320_fk_degree4_factor_block_v1.json',
 'coupled_vector_320_fk_lowdegree_rank_audit_v2.json')]
inputs += [ph.JOIN,Path(sf.__file__),Path(op.__file__),Path(__file__)]
report={'schema':'coupled-vector-320-fk-degree2-84-second-lift-affine-class-v1',
        'passed':True,
        'cases':[{'name':name,'highest_projection_coordinates':coords,
                  'common_coordinate_denominator':den}
                 for name,coords,den in all_coords],
        'degree4_target_type_weights':[x['weight_doubled'] for x in target],
        'degree4_active_factor_rank':21,
        'degree3_homogeneous_scalar_kernel_dimension':2,
        'joint_active_plus_homogeneous_shape':[32,27],
        'joint_active_plus_homogeneous_exact_rank':22,
        'individual_leader_augmented_ranks':[23,23],
        'both_leaders_joint_augmented_rank':23,
        'surviving_leader_combination':[4,-21],
        'surviving_combination_augmented_rank':22,
        'two_support_left_separator':separator,
        'separator_pairings_with_leaders':[-266112,-50688],
        'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'boundary':'At the null special fibre, the two degree-two 84 leading scalar lines have a one-dimensional second-lift factor-surviving subspace, represented by 4*84a-21*84b, after all degree-three scalar homogeneous shifts. This is exact projected highest-factor and joint-rank evidence, not a full invariant degree-four correction, regular-DVR lift, physical readout, or irreducibility theorem.'}
OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
                  'ranks':[21,22,23,22],'survivor':[4,-21]}))
