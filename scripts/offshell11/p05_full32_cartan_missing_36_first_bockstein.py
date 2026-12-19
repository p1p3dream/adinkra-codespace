#!/usr/bin/env python3
"""Decide the first Bockstein of the literal missing count-five 36."""
import argparse,json,math,shutil,subprocess
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_enlarged_null_field_rotations as T

S,Q,A,B,N,L,cl,P,PT=T.S,T.Q,T.A,T.B,T.N,T.L,T.cl,T.P,T.PT
lin=T.lin
FIELD='253a9103600670681681f9142b56876184ad24177827d567d6516618ad655a78'
ROBUST='d5df20b62a7d2f37fbf2102573f7fc1e71fe9e6fe4525c3dc88bf820257e3018'
d0=T.Gd
D=S.dN

def panel(exe,j,ct,ws,gs):
 X=[];profiles=[]
 for r,k in enumerate(T.dims(j,ct,36)):
  z,row=S.panel(j,r,ct,ws,gs,k,exe);X+=z;profiles.append(row)
 return X,profiles

def exact_kernel(cols):
 rows=B.matrix(cols)
 picks=S.modpiv(rows)
 sub={r:rows[r] for r,_,_ in picks}
 rank,kern=cl.exact_kernel(sub,len(cols))
 assert rank==len(picks)
 # The exact identities certify that the modular lower bound is sharp.
 for x in kern:
  assert not lin(x,cols)
 return rank,kern,picks,rows

def source(exe,ws,gs):
 A1,P1=panel(exe,1,3,ws,gs)
 A2,P2=panel(exe,2,3,ws,gs)
 rank1,_,p1,r1=exact_kernel([d0(x) for x in A1])
 rs,K,p2,r2=exact_kernel([d0(x) for x in A2])
 KX=[lin(v,A2) for v in K]
 Y=[d0(A1[i]) for _,i,_ in p1]
 assert all(not d0(x) for x in Y)
 # Actual independent quotient columns, not arbitrary closed inputs.
 pool=Y[:]; reps=[];coords=[]
 for v,z in zip(K,KX):
  if B.rank(B.matrix([*pool,z]),len(pool)+1)>len(pool):
   pool.append(z);reps.append(z);coords.append(list(map(str,v)))
 assert len(reps)==len(A2)-rs-rank1 and len(pool)==len(K)
 S.note('count-three source ranks',rank1,rs,'H2',len(reps))
 return reps,dict(profiles=P1+P2,rank_d1=rank1,rank_d2=rs,closed_dimension=len(K),H2_dimension=len(reps),
   representatives_coordinates_in_ghost_two_basis=coords,
   representatives_sha256=[A.digest(x) for x in reps],
   incoming_minor=S.minor(r1,p1),outgoing_minor=S.minor(r2,p2))

def tau(down):
 rr=A.read('rotation_gauge_second_order',P.T.A.SECOND)
 vv=A.read('changed_vector_complex',P.V.CHANGED_SHA)
 U=[v for r,k in enumerate((20,25,8)) for v in N.panel(
      2,r,PT,P.T.S.groups[0 if r==1 else (r and 2 or 1)],k,False,count=4)]
 u=lin(map(F,rr['first_order']['particular_coefficients']),U)
 omega=P.T.D(u)
 assert A.digest(omega)==vv['evaluation_sha256']['omega']
 return down(T.moment_panel(P.rotate(omega,False,3)))

def solve(exe,checkpoint=None):
 prior=A.read('enlarged_null_field_rotations',FIELD)
 assert A.read('vector_first_normal_robustness',ROBUST)['survives_all_first_normal_vector_primitives']
 ww,act,down=T.representation(36)
 groups=S.groups(N.gs,act)
 coho,src=source(exe,ww,groups)
 if checkpoint:
  checkpoint.write_text(json.dumps(src,indent=2)+'\n')
 witness=next(x for x in prior['field_screens'] if x['type']==36)
 assert not witness['compatible'] and witness['characteristic_zero_boundary_rank']==102
 if not coho:
  return {'schema':'p05-full32-cartan-missing-36-first-bockstein-v1',
    'field_obstruction_sha256':FIELD,'count_three_source':src,
    'first_bockstein_hits_tau':False,
    'reason':'source H2 zero; use the sealed genuine count-five nonboundary certificate'}
 literal=tau(down)
 assert A.digest(literal)==witness['literal_sha256'] and not d0(literal)
 W,P5=panel(exe,2,5,ww,groups)
 Y=[d0(x) for x in W]
 V=[D(x) for x in coho]
 assert all(not d0(x) and not D(x) for x in V)
 cols=[*Y,*V]
 rows=B.matrix([*cols,literal])
 picks=S.modpiv(rows)
 n0=sum(j<len(Y) for _,j,_ in picks)
 n1=sum(j<len(cols) for _,j,_ in picks);n2=len(picks)
 assert n0==102
 S.note('Bockstein joined ranks',n0,n1,n2)
 out={'schema':'p05-full32-cartan-missing-36-first-bockstein-v1',
      'field_obstruction_sha256':FIELD,'count_three_source':src,
      'count_five_boundary_rank_characteristic_zero':102,'count_five_boundary_profiles':P5,
      'ranks_over_good_prime':[n0,n1,n2],'literal_sha256':A.digest(literal)}
 if n1==n2:
  used=[j for _,j,_ in picks];selected=[r for r,_,_ in picks]
  c=L.solve([cols[j] for j in used],literal,selected)
  b=lin([F(x) for x in c],[W[j] if j<len(W) else {} for j in used])
  v=lin([F(x) for x in c],[coho[j-len(W)] if j>=len(W) else {} for j in used])
  assert not d0(v)
  assert lin([1,1],[D(v),d0(b)])==literal
  om1=D(b)
  assert not d0(literal)
  assert not lin([1,1],[D(literal),d0(om1)])
  assert not D(om1)
  out.update(first_bockstein_hits_tau=True,annihilator='(delta)',
   T_support=[len(v),len(b)],T_sha256=[A.digest(v),A.digest(b)],
   Omega_support=[len(literal),len(om1)],Omega_sha256=[A.digest(literal),A.digest(om1)],
   selected_columns=used,coefficients=list(map(str,c)),
   d_T_equals_delta_Omega_verified_coefficients=[0,1,2],
   d_Omega_zero_verified_coefficients=[0,1,2])
 else:
  assert n2==n1+1
  # No promotion from modular rank alone. Bound the rational extra directions by
  # checking that every unselected normal image lies in the selected span.
  used=[j for _,j,_ in picks if j<len(cols)]
  selected=[r for r,j,_ in picks if j<len(cols)]
  deps={}
  for j in range(len(Y),len(cols)):
   if j in used:continue
   c=L.solve([cols[k] for k in used],cols[j],selected)
   assert lin(c,[cols[k] for k in used])==cols[j]
   deps[str(j)]=list(map(str,c))
  out.update(first_bockstein_hits_tau=False,characteristic_zero_joined_rank=n1,
    genuine_joined_span_projection_columns=used,
    exact_dependencies_for_unselected_normal_columns=deps,
    augmented_minor=S.minor(rows,picks),
    scope='Fixed literal tau is not a length-one reduction on this trait; higher torsion lengths are not decided.')
 return out

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--checkpoint',type=Path)
 args=p.parse_args()
 with TemporaryDirectory(prefix='p05-missing-36-beta1-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe,args.checkpoint),indent=2))
if __name__=='__main__':main()
