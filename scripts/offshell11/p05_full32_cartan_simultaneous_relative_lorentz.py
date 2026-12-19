#!/usr/bin/env python3
"""Exact mixed and rotation-pair tests on the 78-slot relative cokernel."""
import json
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
import p05_full32_cartan_triangular_36_pullback_audit as G
import p05_full32_cartan_regular_length_two_channels as L

P=G.P;W=G.W;A=W.A;B=W.B;N=W.N;h=W.h
OLD='f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8'
REG='1d84cc5dd1e7aba66055271780cab8dee28416d8300f1faac12b79d64a2dca9a'
NULL='245e7539b9a8ea182a3f15ba98f275d7b5701534996adde66c9e050ff14ecc7f'
NORM='000b2e01976f9320e58a3646b1ef461e90af785d38bd8992bf88719fc97b9a74'
V=lambda j:j
SC=9
PV=lambda j:10+j
PS=lambda j:26+j
pairs=list(combinations(range(9),2))
Widx={v:42+i for i,v in enumerate(pairs)}
powers=[2]*10+[1]*68

def mat(x):return {k:F(v) for k,v in x.items() if v}
def add(*x):return P.sum_scaled(*x)
def mul(a,b):return P.compose(a,b)
def comm(a,b):return add((1,mul(a,b)),(-1,mul(b,a)))
def div_rows(x):
 return {k:v for k,v in x.items() if k[2]<powers[k[0]]},{
         (i,j,n-powers[i]):v for (i,j,n),v in x.items() if n>=powers[i]}
def par(m,odd=False):
 z={(i,j,n+powers[j]-powers[i]):(-1 if odd else 1)*v for (i,j,n),v in m.items()}
 assert all(n>=0 for i,j,n in z)
 return z

def active_lift(raw,s):
 # The coefficient of delta in [A_a,A_b] contains s_lk [S_l,S_k].
 # Its commutator with S_i is the geometric compact action for -M.
 w=defaultdict(F)
 for (l,k),v in s.items():
  w[l,15-k]+=4*v*h[k]
  w[k,15-l]-=4*v*h[l]
 assert B.clean(w)==raw
 # The trace of a Clifford commutator vanishes: there is no spin-scalar
 # discrepancy.  In the bilinear expansion the two scalar terms cancel
 # pointwise by -h_kl h_munu + h_munu h_kl.
 return len(B.clean(w))

def verify_hom(F,homo,odd):
 onto={(i,j,n+powers[i]):v for (i,j,n),v in homo.items()}
 fro={(i,j,n+powers[j]):(-1 if odd else 1)*v for (i,j,n),v in homo.items()}
 assert onto==F and fro==par(F,odd)

def record(pair,m):
 return {'pair':list(pair),'entries':[(k,str(v)) for k,v in sorted(m.items())]}

def archive():
 assert A.read('triangular_36_pullback_audit',OLD)['arbitrary_fields_without_d_A_equation']
 r=A.read('regular_length_two_channels',REG)
 a,b,c=r['results'];assert all(x['passes'] for x in r['results'])
 assert a['projection']=='vector_to_scalar_raw_trace' and b['projection']=='vector_to_44'
 assert c['projection']=='scalar_to_vector'
 k=F(c['kappa'])
 rev=A.read('regular_vector_36_chains',L.OLD)
 assert rev['chain_maps'][0]['relative_parameter_factor']=='delta'
 assert rev['chain_maps'][1]['relative_field_factor']=='-64 delta iota'
 s=A.read('new_36_null_lorentz',ELORE)
 assert s['parameter_channels'][0]['allowed_vector_coefficient']=='-64'
 ns=A.read('enlarged_null_parameter_spinors',NULL)
 assert all(x['compatible'] for x in ns['screens'])
 n=A.read('null_rotation_return_normalization',NORM)
 assert n['literal_parameter_receipt_sha256']==NULL
 assert n['raw_trace_coefficient']=='1/9'
 return k

ELORE='9a45f5932aea94f4280e7f4c97c96e070d1f8d5d9c04a1ff543f89061719c051'

def arrays(kappa):
 Gamma,dets,c=W.gamma_return()
 assert c=='1/9'
 g= W.Q.A.Q.metric()[1]
 ss,scale,inv=W.P.standard()
 assert all(c==1 for c in scale.values())
 raw=A.read('spinor_input_homotopies',W.P.SP)
 BB=[{(v,s):F(a) for v,s,a in row} for row in raw['B_i_matrix_sparse']]
 Cpar={}
 for a,u,w in product(range(9),range(16),range(16)):
  # Return checked in physical labels; this is the old input basis, not packed.
  l=inv[15-w]
  z=F(h[w],9)*W.O.bases[l].get((a,ss[u]),0)
  x=F(sum(g.get(9*a+v,0)*BB[15-w].get((v,u),0) for v in range(9)),9)/h[w]
  assert z==x
  if z:Cpar[a,u,w]=z
 nd=A.read('null_rotation_return_normalization',NORM)
 assert A.digest(Cpar)==nd['candidate_return_sha256']
 Q=[]
 for i in range(16):
  m=defaultdict(F)
  for v in range(9):
   for s,t in enumerate(W.O.bases[:16]):
    if z:=t.get((v,15-i),0):m[PV(s),V(v),0]+=h[i]*z
  for (v,s),v0 in BB[i].items():m[V(v),PV(s),1]+=v0
  m[PS(i),SC,0]+=1;m[SC,PS(15-i),1]+=h[i]
  for (a,b),k in Widx.items():
   for j in range(16):
    if z:=Gamma[i].get((9*a+b,j),0):m[PS(j),k,0]+=z
  Q.append(mat(m))
 Fld=[]
 for a in range(9):
  m=defaultdict(F)
  for b in range(9):
   m[SC,V(b),0]+=g.get(9*a+b,0)/9 if g.get(9*a+b,0) else F(0)
   if a!=b:m[Widx[tuple(sorted((a,b)))],V(b),0]+=1 if a<b else -1
  m[V(a),SC,1]+=kappa
  for (b,c),k in Widx.items():
   m[V(c),k,1]-=64*g.get(9*a+b,0)
   m[V(b),k,1]+=64*g.get(9*a+c,0)
  for (a0,u,w),z in Cpar.items():
   if a==a0:m[PS(w),PV(u),0]+=z
  Fld.append(mat(m))
 for x in Q:par(x,True)
 for x in Fld:par(x)
 return Fld,Q

def physical_pair(a,b):
 T=[r[1] for r in N.V]
 # B_a has T_a as the upper-right block and delta*U_a lower-left.
 U=[{(47-j,15-i):-h[j-16]*h[i]*c for (i,j),c in x.items()} for x in T]
 r=add((1,B.bracket(T[a],U[b])),(1,B.bracket(U[a],T[b])))
 ra={(i%16,j%16):v for (i,j),v in r.items() if i<16}
 rb={(i%16,j%16):v for (i,j),v in r.items() if i>=16}
 assert ra==rb and all(i//16==j//16 for i,j in r)
 Vdual=N.dual(ra)
 # Geometric commutator uses -[B_a,B_b] on lambda coordinate vector
 # fields; compact action on physical input labels transposes its dual
 # spectator action. The two minus signs therefore cancel.
 # The full geometric multiplicity action must be included for the
 # actual row-division witness, even on rows where delta compacts vanish
 # in the quotient.
 Cv=[defaultdict(F) for _ in range(9)]
 for j,row in enumerate(Vdual):
  for i,t in row.items():Cv[i][j]-=t
 ref=defaultdict(F)
 for i,v in enumerate(Cv):
  for j,t in v.items():ref[V(j),V(i),1]+=t
 for j,row in enumerate(W.O.spec_mat(ra)[:16]):
  for i,t in row.items():ref[PV(j),PV(i),1]-=t
 for (i,j),t in ra.items():ref[PS(i),PS(j),1]+=t
 for (b,c),j in Widx.items():
  for i,t in Cv[b].items():
   if i!=c:ref[Widx[tuple(sorted((i,c)))],j,1]+=t*(1 if i<c else -1)
  for i,t in Cv[c].items():
   if i!=b:ref[Widx[tuple(sorted((b,i)))],j,1]+=t*(1 if b<i else -1)
 return mat(ref),ra

def removed_radical(a,b,Q):
 T=[r[1] for r in N.V]
 La={(31-i,mu):F(c*h[i-16],2) for (mu,i),c in T[a].items()}
 Lb={(31-i,mu):F(c*h[i-16],2) for (mu,i),c in T[b].items()}
 # [A_a,A_b] with A=1/2 T h S R.  After writing both products
 # as commutators, the two scalar terms cancel identically.
 c=defaultdict(F);s=defaultdict(F)
 for (k,mu),x in La.items():
  for (l,nu),y in Lb.items():
   if k+l==15:c[mu,nu]-=x*y*h[k]
   if mu+nu==15:s[l,k]+=x*y*h[mu]
 RR=add(*[(v,comm(Q[i],Q[j])) for (i,j),v in c.items() if v])
 return RR,B.clean(s),B.clean(c)

def main():
 kappa=archive()
 Fld,Q=arrays(kappa)
 assert all((h[j]-h[i])*(i+j==15)==0 for i,j in product(range(16),repeat=2))
 FP=[par(x) for x in Fld]; QP=[par(x,True) for x in Q]
 mixed=[];mden=0;rden=0;mh=[];rh=[]
 for a,i in product(range(9),range(16)):
  # Both Clifford-right factors anticommute with each left R, including the
  # normal contraction.  Their even product therefore commutes with every R.
  d=comm(Fld[a],Q[i]);bad,hom=div_rows(d)
  assert comm(FP[a],QP[i])==par(d,True)
  if not bad:verify_hom(d,hom,True)
  if hom:mh.append(record((a,i),hom))
  mden+=len(hom)
  if bad:mixed.append({'pair':[a,i],'entries':[(k,str(v)) for k,v in sorted(bad.items())]})
 rot=[];meta=[]
 for a,b in combinations(range(9),2):
  ref,raw=physical_pair(a,b)
  rr,s,c=removed_radical(a,b,Q)
  # Active spin part of the geometric commutator cancels its matching
  # left-active quadratic.  This expression is the surviving multiplicity map.
  active_support=active_lift(raw,s)
  for i in range(16):
   want=add(*[(v,{(j,k,n+1):c for (j,k,n),c in Q[r].items()})
       for (r,t),v in raw.items() if t==i])
   got=comm(ref,Q[i])
   assert got==want,(a,b,i,len(add((1,got),(-1,want))))
  E=add((1,ref),(-1,rr))
  dist=add((1,comm(Fld[a],Fld[b])),(-1,E))
  assert add((1,comm(FP[a],FP[b])),(-1,par(E)))==par(dist)
  bad,hom=div_rows(dist)
  if not bad:verify_hom(dist,hom,False)
  if hom:rh.append(record((a,b),hom))
  rden+=len(hom)
  meta.append({'pair':[a,b],'raw_compact_reference_support':len(ref),'radical_correction_support':len(rr),
               'active_correction_coefficients':len(s),'active_commutator_matrix_support':active_support,'remaining_support':len(bad)})
  if bad:rot.append({'pair':[a,b],'entries':[(k,str(v)) for k,v in sorted(bad.items())]})
 print(json.dumps({'schema':'p05-full32-cartan-simultaneous-relative-lorentz-v1',
  'prior_pinned_pullback_sha256':OLD,'length_two_receipt_sha256':REG,
  'length_one_null_parameter_sha256':NULL,'kappa':str(kappa),
  'target_row_powers':powers,'field_slot_order':'vector 0..8, scalar 9, vector-spinor 10..25, scalar-spinor 26..41, antisymmetric lexicographic 42..77',
  'corrected_mixed_commutator':'zero by right/left Clifford anticommutation, including normal',
  'actual_right_left_radical_mixed_normal_coefficients_checked':256,
  'all_relative_field_and_parameter_residual_signs_checked':True,
  'rotation_reference':'geometric compact multiplicity minus actual removed left-active/radical bracket',
  'all_compact_reference_charge_commutators_checked':36*16,
  'all_active_spin_corrections_checked':36,
  'mixed_pairs_checked':144,'rotation_pairs_checked':36,'mixed_residual':mixed,'rotation_residual':rot,
  'mixed_divisible_entries':mden,'rotation_divisible_entries':rden,
  'mixed_relative_homotopies':mh,'rotation_relative_homotopies':rh,
  'rotation_metadata':meta,'scope':'Relative cokernel only. A nonzero entry excludes the fixed simultaneous relative maps, not other coefficients or full ambient constructions.'},indent=2))
if __name__=='__main__':main()
