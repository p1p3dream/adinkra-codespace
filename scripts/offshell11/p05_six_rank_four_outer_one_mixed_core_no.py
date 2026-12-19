"""Test the zero-deviation TN core for both mixed-deviation orientations at outer rank one."""
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read
t=s.Symbol('t'); info,h=read('six-rank-four-outer-two-mixed-probe-no-20261202.json','157f455e3df1f401e3a046aada02063d49d2ccc383759f5487a33157daa567bb')
a,_=read('p05_doublet_carrier_rank4_visible_two_projected_no-20261202.json',info['inputs'][0]); n=mf(2,18,a['shared_parity_kernel_basis_quadratic_coefficients']).to_Matrix()
tn,_=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',info['inputs'][1])
pol=s.Poly(info['cases'][0]['quartic'],t).clear_denoms()[1]
p,ip=173,80
assert pol.degree()==4 and s.isprime(p) and ip**2%p==p-1
assert info['cases'][0]['quartic']==info['cases'][1]['quartic']
roots=[u for u in range(p) if pol.eval(u)%p==0]
assert len(roots)==4 and pol.LC()%p
records=[]
def red(z,sign=1):
 a,b=s.sympify(z).as_real_imag()
 def rat(a):
  u,v=map(int,a.as_numer_denom());return u*pow(v,-1,p)%p
 return (rat(a)+sign*ip*rat(b))%p
def kern(X):
 rr,pv=DomainMatrix.from_Matrix(X.T).convert_to(s.GF(p)).rref()
 f=[j for j in range(X.rows) if j not in pv];l=s.zeros(len(f),X.rows);rr=rr.to_Matrix()
 for j,r in enumerate(f):
  l[j,r]=1
  for i,k in enumerate(pv):l[j,k]=-rr[i,r]%p
 return l,f
sf,T,N,_=bind()
for i,side in enumerate(sf):
 K=[M*T*N for M in side['K']]; S=side['Si']
 G=[[ (da(x)*S*y).to_Matrix() for y in K] for x in K]
 assert all(G[1][j].is_zero_matrix and G[j][1].is_zero_matrix for j in (0,2))
 ref=(G[1][1]/2-G[0][0]).row_join(-G[0][2]).col_join((-G[2][0]).row_join(G[1][1]/2-G[2][2])).applyfunc(red)
 maps=[mf(6,4,h).to_Matrix() for h in tn['cases'][i]['outer_maps']]
 def coord(u,sign):
  Q=sum([n[:,6*j:6*j+6]*u**j for j in range(3)],s.zeros(2,6)).applyfunc(lambda z:red(z,sign))
  M=[(Q*A.applyfunc(lambda z:red(z,sign)))%p for A in maps]
  L,f=kern(M[0].col_join(M[1]));assert f==[2,3] and len(DomainMatrix.from_Matrix(Q).convert_to(s.GF(p)).rref()[1])==2
  return Q,L
 for u in roots:
  for v in roots:
   Q,L=coord(u,1);Z,B=coord(v,-1)
   R=(L*s.diag(Q,Q)*ref*s.diag(Z,Z).T*B.T)%p
   m=s.Matrix.hstack(*[(L*s.diag(e,e)*B.T).reshape(4,1) for e in [s.eye(4)[:,j].reshape(2,2) for j in range(4)]])%p
   x=m.inv_mod(p)*R.reshape(4,1) if m.det()%p else None
   ds=[int(R.det())%p,int(m.det())%p,int(x.reshape(2,2).det())%p]
   assert all(ds)
   records.append(dict(zero_deviation_side=i,root=u,adjoint_root=v,det_reference=ds[0],det_map=ds[1],det_correction=ds[2]))
print(json.dumps(dict(quartic_chart_receipt=h,prime=p,i_mod_prime=ip,roots=roots,cases=records,
                 scope="TN middle-deviation ranks (0,1) or (1,0) on common TN two-plane with two-dimensional graph-zero probe budget and rank-one restricted core cap"),indent=2))
