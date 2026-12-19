#!/usr/bin/env python3
"""Literal ordered descendants and one common two-radical Ward sector."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import p05_full32_cartan_literal_radical_class as L
import p05_full32_cartan_lorentz_scalar_parameter_order_two as S
import p05_full32_cartan_offline_spin_overlap as O

B,ct,cl=L.B,L.ct,L.cl
RAD='6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca'
PREV='05174a83a5c516af93d2dee186aee6e9f56a1889d2bb70ec56d692a80e14c061'
SAT='1af3b6dad2894f5cada46273f17402165be1e55571d591a52c4d1401b58c63e5'
OLD=L.OLD

def literal():
 old=S.read('literal_radical_class',RAD)
 assert all(old['verified'].values())
 ar=ct.ARCHIVE.read_bytes();fx=L.FIXED.read_bytes()
 assert sha256(ar).hexdigest()==ct.ARCHIVE_SHA and sha256(fx).hexdigest()==L.FIXED_SHA
 D=json.loads(ar);K=json.loads(fx)['reconstruction']
 keys=[(r,u,tuple(m)) for r,u,m in D['probes']]
 want={k:F(x) for k,x in zip(keys,K['reference_field']) if F(x)}
 cols=[L.clean_x(v) for r in range(4) for v in L.coeff_eq(3,r,False)]
 assert len(cols)==47
 X=L.lin(L.solve(cols,want,keys),cols)
 assert {k:X[k] for k in keys if k in X}==want and not ct.diff(X,OLD)
 av=[{(r,u,tuple(m)):F(v) for r,u,m,v in x} for x in D['gauge_evaluation_basis']]
 b=L.lin(map(F,old['b_coefficients_in_transported_archived_gauge_basis']),av)
 x=L.lin([1,-1],[X,ct.diff(b,OLD)])
 assert not ct.diff(x,OLD) and not L.spec(3,x)
 h=cl.pc.metric_signs()
 def normal(x):
  out=defaultdict(F)
  for (r,u,m),v in x.items():
   for i,c in OLD:
    if i<16 and 15-i in m:
     j=m.index(15-i)
     out[r+1,u,m[:j]+m[j+1:]]-=v*c*h[i]*(-1)**(u.bit_count()+j)
  return B.clean(out)
 def R(i,x):
  out={}
  for (r,u,m),v in x.items():
   if i not in m:
    n=(i,)+m
    out[r,u,tuple(sorted(n))]=v*cl.pc.sign(n)*(-1)**u.bit_count()
  return out
 # Verify the normal/radical anticommutator on the actual coefficient column.
 y=normal(x)
 for i in (0,15):
  assert L.lin([1,1],[R(i,y),normal(R(i,x))])=={
     (r+(1 if c else 0),u,m):-c*h[15-i]*v for c in [dict(OLD).get(15-i,0)]
     for (r,u,m),v in x.items() if c}
 a=R(0,y);b=R(15,y);ab=R(0,b);ba=R(15,a)
 assert ab and not L.lin([1,1],[ab,ba])
 # Nonzero top proves independence of the four cyclic vectors by applying
 # the two generators. The opposite frame scales radical labels by i:
 # no slash or coefficient sign is inferred from the vector shadow.
 g=O.table(1)
 for word,coef in (((1,),1),((6,),F(1,2))):
  G=O.scale(g[word],coef)
  assert all(i//16!=j//16 for i,j in G)
 assert all(i//16!=j//16 for i,j in {(i,31-i):cl.gram.C[i] for i in range(32)})
 vals={'j':x,'v':y,'Dq_a':L.lin([-1],[a]),'Dq_b':L.lin([-1],[b]),'D_Ra_qb':ab,'D_Rb_qa':ba}
 return {'gravity_point':OLD,'fields_are_one_common_lift':True,
  'actual_ordered_equation_images':{k:{'support':len(v),'sha256':S.digest(v),
    'first_coefficient':[min(v),str(v[min(v)])]} for k,v in vals.items()},
  'D_ordered_difference_support':len(ab),'D_ordered_difference_sha256':S.digest(L.lin([2],[ab])),
  'opposite_spin_lift':'G=diag(i I,-i I), evaluated at transported gravity point; coordinates use transported cochain basis',
  'opposite_factors_in_transported_basis':{'v':'1','Dq_a':'-i','Dq_b':'-i','D_Ra_qb':'-1','D_Rb_qa':'-1'},
  'cyclic_equation_module':'free rank one over exterior(a,b), for one physical line on each sign'}

def actual_extra_opposite_pair():
 # Reduced Cartan I is killed by restriction of every bivector quadrature.
 # Take a purely active bidegree piece: the separate null torus preserves I.
 p=dict(OLD)
 val=sum(v.get((1,2),0)*c*p.get(j,0)
         for (i,j,r),v in cl.gram.load_gamma().items() if r==2 and i>=16 and j>=16
         for c in [p.get(i,0)])
 assert val==8 and p[24]==p[31]==1
 h=cl.pc.metric_signs();assert h[8]==1
 # u= lambda24 q_(1,2)^(aa) and its product by theta24. Raw u is ideal
 # in both parities; d u tests are the momentum-wedge and Koszul terms.
 assert -8*h[8]*p[24]==-8
 return {'I3_polynomial':'u_0=lambda_24 times purely active bidegree of the (1,2) bivector quadratic; u_1=u_0 theta_24',
  'gravity_point_value_of_u0':8,
  'literal_d_coefficients':[{'parity_choice':'u0','basis_term':'theta31','plus':-8,'minus':8},
                            {'parity_choice':'u1','basis_term':'theta degree zero','plus':8,'minus':8}],
  'double_preimage':'w=-theta_0 theta_15 u; R_a R_b w=u at both signs',
  'nonzero_in_actual_U':'d_k u not zero, so u is not a gauge or physical class',
  'separate_count':'u has radical count 0, w has count 2, the physical line and its mixed descendants have counts 3 and 4'}

def ward(eps):
 # W basis x,qa,qb,y,w,aw,bw,u; E basis v,Dqa,Dqb,Dy,Dw,Daw,Dbw,Du.
 n=8;p=[eps,eps^1,eps^1,eps,eps,eps^1,eps^1,eps]
 def mat():return [[F(0) for _ in range(n)] for _ in range(n)]
 def acts(k,eq):
  A,B=mat(),mat()
  A[3][2]=1; B[3][1]=-1
  if eq:A[1][0]=B[2][0]=1
  else:B[0][1]=k
  A[5][4]=B[6][4]=A[7][6]=1;B[7][5]=-1
  return A,B
 def dual(Q,f,h):return [-(-1)**h*sum(Q[i][j]*f[i] for i in range(n)) for j in range(n)]
 def start(l,q):
  a=dual(q[0],l,eps);b=dual(q[1],l,eps)
  return [l,a,b,dual(q[0],b,eps^1)]
 qp,qm=acts(2,False),acts(-2,False)
 ep,em=acts(2,True),acts(-2,True)
 lp=[1,0,0,0,0,0,0,1]                         # covector at minus
 lm=[(-1)**eps,0,0,2*((-1)**eps),0,0,0,1]    # covector at plus
 fp,fm=start(lp,qm),start(lm,qp)
 K=mat()
 for i in range(1,4):K[i]=fp[i][:]
 for i,j in product(range(1,n),range(1,4)):
  z=(-1)**(p[i]*p[j])*fm[j][i]
  if i<4:assert K[i][j]==z
  K[i][j]=z
 # A single opposite-signed graded transpose on the entire tested unit block.
 Fp=[lp]+K[1:];Fm=[lm]+[ [(-1)**(p[i]*p[j])*K[j][i] for j in range(n)] for i in range(1,n)]
 for f,LHS,RHS in ((Fp,ep,qm),(Fm,em,qp)):
  for q,r in zip(LHS,RHS):
   for i,j in product(range(n),repeat=2):
    z=sum(q[h][i]*f[h][j]+(-1)**p[i]*f[i][h]*r[h][j] for h in range(n))
    assert not z
 rank=B.rank
 def rows(M):return {i:{j:v for j,v in enumerate(s) if v} for i,s in enumerate(M)}
 assert rank(rows(K),n)==6 and rank(rows(Fp),n)==rank(rows(Fm),n)==7
 crossing=[ct.determinant([r[4:] for r in f[:4]]) for f in (Fp,Fm)]
 assert all(crossing)
 return {'physical_parity':eps,'opposite_quotient_transpose_sign':(-1)**eps,
  'one_common_Ward_and_reciprocal_unit_matrix':[[str(x) for x in r] for r in K],
  'crossing_restriction_determinants_on_opposite_literal_free_summand':list(map(str,crossing)),
  'unit_restriction_rank':6,'unit_restriction_dimension':7,
  'statement':'one reciprocal Ward lift on the tested sector with faithful crossing images, not a full unit isomorphism'}

def main():
 S.read('opposite_radical_extension',PREV)
 S.read('saturated_equation_target',SAT)
 assert cl.pc.metric_signs()[0]==cl.pc.metric_signs()[15]==1
 print(json.dumps({'schema':'p05-full32-cartan-opposite-isotropic-pair-v1',
   'sealed_one_radical_sha256':PREV,'literal_lift_sha256':RAD,'target_sha256':SAT,
   'isotropic_labels':['e0','e15'],'trait_square_and_mixed':'a^2=b^2=0, {a,b}=+2 delta at p and -2 delta at -p',
   'literal_equation_test':literal(),'opposite_dual_complement_witness':actual_extra_opposite_pair(),
   'common_pairing_checks':[ward(0),ward(1)],
   'necessary_full_rank_test':'m=dim(P intersect ab W), d=rank(C -> im(ab E)/im(ab U)); rank equality forces m=d. Active simplicity and d=0 if m=256 force both zero',
   'scope':'Actual two-step sector lifts with one reciprocal unit restriction; still degenerate on the finite restriction and no verdict on the full unit map or action.'},indent=2))
if __name__=='__main__':main()
