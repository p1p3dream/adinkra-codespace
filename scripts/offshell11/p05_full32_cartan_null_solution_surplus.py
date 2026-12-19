#!/usr/bin/env python3
"""Exact compact-corner tests for extra null solutions in the marked pullback."""
from collections import Counter
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import shutil
import subprocess

import p05_full32_cartan_enlarged_null_field_rotations as E
import p05_full32_cartan_scalar_partner_second_radical as S

B,L,cl,Q=S.B,S.L,S.cl,S.Q
A=S.A
C=S.C
U=Counter(C['U'])
V=Counter(C['V'])
PANEL=(
 (1,9),(1,16),(1,36),(1,44),(1,84),(1,126),
 (2,1),(2,36),(2,44),(2,84),(2,126),
 (3,9),(3,44),(3,84),(3,126),
 (4,1),(4,44),(5,1),
 (0,9),(0,16),(0,36),(0,84),(0,126),
)
ANCHORS={
 'literal_radical_class':'6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca',
 'changed_vector_complex':'35024ddbb971b4a953bb56a0772e3035d89e7a91a73c31f4a0b9a1bf6c95b473',
 'omega_trace_length_one':'350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001',
 'scalar_attachment_partner':'8deaa390bb5cb654633f2e8bb2381c79d52190f238c1ca9dcf192b056c890263',
 'null_rotation_obstruction':'84d2736dbfd4e3f4fd9474a0f5aae8f798376a73beb05c094d30c14c89246bf5',
 'lorentz_scalar_parameter_order_two':'c7e743bd44708578dd3264fa3e1aba5cfc0894f157f4a8f2a5310ed5bc0012b2',
 'scalar_partner_second_radical':'4f938531cee6a2cb7bca000548d2021146c2c61c5fbe0260c0c2cdb8c0f6eb48',
 'missing_36_spinor_return':'1fdca6d9ce7839cbb0f354e2923b1c77665fdfcbbe5420821e9802aa989d25b3',
 'missing_36_first_bockstein':'4e1fd5af5426094d4e8a5db21f9e0cdd25be30bf4418d95d2cb953e1aa1e4fb1',
}
SOURCE_IMAGE = [(2,9,6,9),(1,1,5,1),(3,16,5,16),(2,16,4,16),(3,36,5,36)]
SUPPLEMENT=((1,128),(2,128),(3,128),(4,16),(6,1),(4,36))
def bind():
 a={k:A.read(k,v) for k,v in ANCHORS.items()}
 n=a['null_rotation_obstruction']
 assert n['verified_Cartan_dz_zero'] and n['d1_adjoined_literal_z_rank']==n['d1_rank']+1
 n=a['lorentz_scalar_parameter_order_two']
 assert n['second_order_augmented_rank']==n['second_order_image_rank']+1
 assert F(n['coefficient_in_sealed_count_five_nonboundary_line'])
 n=a['changed_vector_complex']
 assert F(n['literal_order_two_detector_on_omega'])==1 and n["verified_Cartan_coefficients"]["D_u_equals_omega"] and n["verified_Cartan_coefficients"]["d0_omega"]==0
 assert a['omega_trace_length_one']['trace_class_annihilator']=='(delta)'
 assert a['missing_36_first_bockstein']['first_bockstein_hits_tau']
 assert next(x for x in a['missing_36_spinor_return']['results'] if x['type']==432)['rank_over_good_prime'][0]==20
 assert a['scalar_partner_second_radical']['spinor_length_one']['annihilator']=='(delta)'
 assert len({(c,t) for c,t,C,ty in SOURCE_IMAGE})==5
 assert len({(C,ty) for c,t,C,ty in SOURCE_IMAGE})==5
 return {'sealed_inputs':ANCHORS,
         'source_slots_by_parameter_count_type_then_field_count_type':SOURCE_IMAGE,
         'P_multiplicity_dimension':sum(t for _,t,_,_ in SOURCE_IMAGE),
         'P_dimension_with_active_simple':256*sum(t for _,t,_,_ in SOURCE_IMAGE),
         'H2_A_zero':'ordinary archived split gauge and reducibility comparison'}
def character(ty):
 if ty==16:return U
 if ty==128:return C['tensor'](U,V)-U
 if ty==432:return C['tensor'](U,C['power'](C['V'],2,True))-C['tensor'](U,V)
 if ty in (84,126):return C['power'](C['V'],{84:3,126:4}[ty],True)
 return E.covs(ty)

def dims(j,count,ty):
 char=character(ty)
 return [sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](min(j-r,r)-i)),
           tuple(j+2*(k<i) for k in range(4))) for i in range(min(j-r,r)+1))
         for r in range(min(j,count)+1)
         for rem in [C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),char)]]

def rep(ty):
 if ty==16:return S.W,lambda q:q
 if ty==432:
  import p05_full32_cartan_missing_36_spinor_return as M
  w,act,_=E.representation(36)
  return M.reduction(ty,M.spectral(E.N.gs,act)[ty],w,act)[:2]
 if ty not in (84,126):return E.representation(ty)[:2]
 n={84:3,126:4}[ty]
 words=list(combinations(range(9),n))
 idx={m:i for i,m in enumerate(words)}
 w=[tuple(sum(E.N.vw[i][j] for i in m) for j in range(4)) for m in words]
 _,vrep,_=E.representation(9)
 def act(q):
  V0=vrep(q)
  return [{idx[m]:c for m,c in B.exterior(word,V0).items()} for word in words]
 return w,act

def screen(count,ty,exe,groups):
 row=[dims(j,count,ty) for j in (1,2,3)]
 profiles=[]
 @lru_cache(None)
 def get(j):
  cc=[]
  for r,n in enumerate(row[j-1]):
   if not n:continue
   x,p=S.panel(j,r,count,*groups,n,exe,spinor=ty in (16,128,432))
   cc+=x;profiles.append(p)
  assert len(cc)==sum(row[j-1])
  return cc
 @lru_cache(None)
 def out(j):
  y=[Q.D(z) for z in get(j)]
  assert all(not Q.D(z) for z in y)
  return y
 use_prior=(count,ty)==(2,432)
 rank_known=20 if use_prior else None
 r0=rank_known if use_prior else len(S.modpiv(B.matrix(out(1))))
 second=B.matrix(out(2))
 r2=len(S.modpiv(second)); rs=[r0,r2]
 width=len(get(2));assert sum(rs)<=width
 base={'count':count,'type':ty,'bidegrees':row,'source_profiles':profiles,
       'modular_lower_bounds':rs,'nullity_bound_from_d_squared':width-sum(rs)}
 if use_prior:
  base['d1_exact_rank_from_archived_minor_and_injective_d0']=r0
 if sum(rs)==width:
  return {**base,'exhausted':True}
 rk,ker=cl.exact_kernel(second,width)
 if rk+r0==width:return {**base,'exact_ranks':[r0,rk],'exhausted':True}
 if not use_prior:
  r0,_=cl.exact_kernel(B.matrix(out(1)),len(get(1)))
 assert rk+r0<=width and rk>=rs[1] and r0>=rs[0]
 if rk+r0==width:return {**base,'exact_ranks':[r0,rk],'exhausted':True}
 for co in ker:
  u=L.lin(co,get(2))
  assert u and not Q.D(u)
  aug=B.matrix([*out(1),u]);p=S.modpiv(aug)
  if len(p)==r0+1:
   return {**base,'exact_ranks':[r0,rk],'cohomology_multiplicity':width-r0-rk,
      'cycle_exact_nonboundary_outside_P_by_count_type':True,
      'cycle_in_ghost_two_eval_basis':list(map(str,co)),
      'cycle_sha256':A.digest(u),'cycle_support':len(u),
      'augmented_minor':S.minor(aug,p),'exhausted':False}
 raise AssertionError('characteristic-zero class found but require a good-prime or exact augmented minor')

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--supplement',action='store_true')
 p.add_argument('--type432',action='store_true')
 p.add_argument('--all',action='store_true',help='run all disjoint panels for full receipt replay')
 p.add_argument('--bind-only',action='store_true')
 p.add_argument('--adopt-primary',type=Path,help='join already completed primary panels without rerunning')
 a=p.parse_args()
 bindings=bind()
 if a.bind_only:
  print(json.dumps(bindings,indent=2))
  return
 g=B.compact_lie()
 cl.pc.active_data=lru_cache(None)(cl.pc.active_data)
 panels=[];cache={}
 covered={(c,t) for c,t,_,_ in SOURCE_IMAGE}
 agenda=(*PANEL,*SUPPLEMENT,(2,432)) if a.all else (((2,432),) if a.type432 else (SUPPLEMENT if a.supplement else PANEL))
 assert not any((c,t) in covered for c,t in agenda)
 with TemporaryDirectory(prefix='p05-cartan-null-sol-') as td:
  exe=str(Path(td)/'kernel')
  subprocess.run([shutil.which('c++') or shutil.which('clang++'),'-O3','-std=c++17',str(Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
  for c,t in agenda:
   if t==128 and t not in cache:
    cache[t]=(E.P.O.wfull[16:144],E.P.groups(16,144))
   if t not in cache:
    w,action=rep(t)
    cache[t]=(w,S.groups(g,action))
   z=screen(c,t,exe,cache[t]);panels.append(z)
   S.note('surplus',c,t,z.get('exact_ranks',z['modular_lower_bounds']),z.get('cohomology_multiplicity',0))
   if not z['exhausted']:break
 if a.adopt_primary:
  old=json.loads(a.adopt_primary.read_text())
  panels=[*old['panels'],*panels]
 print(json.dumps({'schema':'p05-full32-cartan-null-solution-surplus-v1',
  'panel_point':S.PT,'post_specialization':True,'actual_image_bindings':bindings,'panels':panels,
  'P_free_432_control':{'count':2,'type':432,'dimensions_by_ghost':[sum(dims(j,2,432)) for j in range(5)],'P_multiplicity':0,'archived_incoming_rank_over_good_prime':20,'d0_injectivity_upper_bound_on_incoming_rank':20},
  'remaining_example_sectors':[{'count':3,'type':t,'dimensions_ghosts_1_2_3':[sum(dims(j,3,t)) for j in (1,2,3)],'P_multiplicity':int(t==36)} for t in (36,432) if t not in {u['type'] for u in panels if u['count']==3}]},indent=2))
if __name__=='__main__':main()
