#!/usr/bin/env python3
"""Count-three 36 actual P and count-three 432 in Cartan H2."""
import json
import shutil
import subprocess
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import p05_full32_cartan_null_solution_surplus as N
import p05_full32_cartan_missing_36_first_bockstein as K

A,B,S,L=N.A,N.B,N.S,N.L
BETA='4e1fd5af5426094d4e8a5db21f9e0cdd25be30bf4418d95d2cb953e1aa1e4fb1'
JOIN='69f3ac79dca79dd8392cabb2ba61dfad0a92f50fc8b40c61167efb22c3564899'
def known_36(exe,w,act):
 j=A.read('missing_36_first_bockstein',BETA)
 old=j['count_three_source']
 assert j['first_bockstein_hits_tau'] and j['annihilator']=='(delta)'
 assert (old['rank_d1'],old['rank_d2'],old['closed_dimension'],old['H2_dimension'])==(21,32,22,1)
 assert old['incoming_minor']['determinant_mod_prime'] and old['outgoing_minor']['determinant_mod_prime']
 assert len(old['incoming_minor']['columns'])==21 and len(old['outgoing_minor']['columns'])==32
 g=S.groups(N.E.N.gs,act)
 # Rebuild only the saved ghost-two basis to identify the actual P column.
 X,profiles=K.panel(exe,2,3,w,g)
 assert len(X)==54 and old['profiles'][2:]==profiles
 co=list(map(F,old['representatives_coordinates_in_ghost_two_basis'][0]))
 y=L.lin(co,X)
 assert A.digest(y)==old['representatives_sha256'][0] and not K.d0(y)
 # The first 145 columns in the saved solve are the count-five ghost-two boundary source.
 d5=sum(N.dims(2,5,36))
 assert d5==145
 norm=F(j['coefficients'][j['selected_columns'].index(d5)])
 assert norm
 T0=L.lin([norm],[y])
 assert A.digest(T0)==j['T_sha256'][0] and len(T0)==j['T_support'][0] and not K.d0(T0)
 return {'count':3,'type':36,'dimensions_ghosts_1_2_3':[24,54,45],
  'archived_nonzero_rank_minor_determinants_mod_65521':[old['incoming_minor']['determinant_mod_prime'],old['outgoing_minor']['determinant_mod_prime']],
  'exact_rank_sum':53,'ranks':[21,32],
  'actual_T0_sha256':A.digest(T0),'actual_T0_support':len(T0),'actual_T0_nonzero_multiple_of_archived_quotient_basis':str(norm),
  'actual_T0_d0_zero':True,'actual_T0_nonboundary':'archived first Bockstein is nonboundary on this exact T0',
  'h2_multiplicity':1,'P_multiplicity':1,'surplus':0}

def panel_432(exe,w,a36):
 import p05_full32_cartan_missing_36_spinor_return as M
 w,act,_=M.reduction(432,M.spectral(N.E.N.gs,a36)[432],w,a36)
 g=S.groups(N.E.N.gs,act)
 bd=[N.dims(i,3,432) for i in (1,2,3)]
 assert [sum(p) for p in bd]==[50,137,163]
 X=[];profiles=[]
 for j in (1,2):
  pool=[]
  for r,m in enumerate(bd[j-1]):
   a,prof=S.panel(j,r,3,w,g,m,exe,spinor=True)
   pool+=a;profiles.append(prof)
  X.append(pool)
 Y=[[N.Q.D(x) for x in p] for p in X]
 assert all(not N.Q.D(x) for p in Y for x in p)
 rows=[B.matrix(p) for p in Y];mods=[S.modpiv(W) for W in rows]
 rr=list(map(len,mods))
 assert sum(rr)<=137
 ans={'count':3,'type':432,'dimensions_ghosts_1_2_3':[50,137,163],
  'bidegrees_ghosts_1_2_3':bd,'stabilizer_profiles':profiles,'P_multiplicity':0,
  'modular_rank_lower_bounds':rr,'minors':[S.minor(W,p) for W,p in zip(rows,mods)],
  'd_squared_zero_on_both_sources':True}
 if sum(rr)==137:
  return {**ans,'exact_ranks':rr,'surplus':0,'proof':'lower rank minors sum to full dimension and d squared zero'}
 # Compute rational ranks only on pivotal rows, then check every rational
 # relation on all original rows. If a prime missed a pivot use exact fallback.
 def exact(j):
  W=rows[j];cols=Y[j]
  picked=mods[j]
  rank,ker=N.cl.exact_kernel({r:W[r] for r,_,_ in picked},len(cols))
  assert rank==len(picked)
  if any(L.lin(v,cols) for v in ker):rank,ker=N.cl.exact_kernel(W,len(cols))
  assert all(not L.lin(v,cols) for v in ker)
  return rank,ker
 r1,_=exact(0);r2,ker=exact(1)
 assert r1+r2<=137
 if r1+r2==137:
  return {**ans,'exact_ranks':[r1,r2],'surplus':0,'proof':'literal rational nullspace relations and exact rank complement'}
 for co in ker:
  x=L.lin(co,X[1]);assert x and not N.Q.D(x)
  aug=B.matrix([*Y[0],x]);p=S.modpiv(aug)
  if len(p)!=r1+1:continue
  return {**ans,'exact_ranks':[r1,r2],'surplus':137-r1-r2,
    'witness_coordinates_in_ghost_two_eval_basis':list(map(str,co)),'witness_sha256':A.digest(x),
    'witness_support':len(x),'outside_boundaries_plus_P_minor':S.minor(aug,p)}
 raise AssertionError('rational deficit but no witness with the selected good prime')

def main():
 assert A.read('null_solution_surplus',JOIN)['post_specialization']
 N.cl.pc.active_data=lru_cache(None)(N.cl.pc.active_data)
 with TemporaryDirectory(prefix='p05-count-three-36-432-') as dd:
  exe=str(Path(dd)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  subprocess.run([cc,'-O3','-std=c++17',str(Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
  w,act,_=N.E.representation(36)
  z=known_36(exe,w,act)
  S.note('bound actual count-three P, 36',z['ranks'],z['actual_T0_sha256'])
  a=panel_432(exe,w,act)
  S.note('count-three 432',a['exact_ranks'],a['surplus'])
 print(json.dumps({'schema':'p05-full32-cartan-count-three-surplus-v1','archived_36_Bockstein_sha256':BETA,
                   'previous_disjoint_panels_sha256':JOIN,'36':z,'432':a,
                   'scope':'Decides just the two requested count-three sectors; does not exhaust other Cartan counts and isotypes.'},indent=2))
if __name__=='__main__':main()
