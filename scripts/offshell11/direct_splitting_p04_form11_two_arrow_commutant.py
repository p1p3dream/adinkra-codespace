#!/usr/bin/env python3
"""Exact first-jet commutant obstruction for the frozen P04 form11 arrows."""
import hashlib, json, sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
XGATE=ROOT/'results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json'
OUT=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/receipt.json'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def add(d,k,v):
 z=d.get(k,0)+v
 if z:d[k]=z
 else:d.pop(k,None)
def main():
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 form.RANK=1;form.TRIPLES=list(combinations(range(11),1))
 gamma,charge=form.gamma_data()
 block=next(b for b in json.loads(SOLUTION.read_text())['per_irrep'] if b['irrep']=='form1')
 A=[[Q(z) for z in row] for row in block['coefficient_matrix']]
 assert json.loads(XGATE.read_text())['blocks'][0]['full_constant_X_surjection'][0]['modular_rank']==22
 def old_trace_basis(u,s):
  mid,a=gamma[u][s]
  return [(v,gamma[v][mid][0],Q(form.ETA[v]*a*gamma[v][mid][1],11)) for v in range(11)]
 def x_image(src):
  out={}
  for v,s,z in src:
   for copy in (0,1):
    for j,beta,value in form.source_coefficients(charge,gamma,copy,v,s):add(out,(copy,j,beta),z*value)
  return out
 PA=((Q(1,11),Q(-1,11)),(Q(-10,11),Q(10,11)))
 assert all(sum(PA[i][k]*PA[k][j] for k in (0,1))==PA[i][j] for i in (0,1) for j in (0,1))
 x_checks=base_nonzero=0
 for u in range(11):
  for s in range(32):
   src=old_trace_basis(u,s); nested={}; original={}
   for v,t,z in src:
    add(original,(v,t),z)
    for vv,tt,zz in old_trace_basis(v,t):add(nested,(vv,tt),z*zz)
   assert nested==original
   left=x_image(src);base=x_image([(u,s,Q(1))]);right={}
   for (copy,j,beta),z in base.items():
    for out in (0,1):add(right,(out,j,beta),PA[out][copy]*z)
   assert left==right
   x_checks+=len(set(left)|set(right));base_nonzero+=len(base)
 def y_image(copy,j,alpha):
  out={}
  for u in range(11):
   for s in range(32):
    z=sum(A[copy][i]*form.y_entry(gamma,order,form.TRIPLES[j],0,u,alpha,s)
          for i,order in enumerate(form.ORDERS))
    if z:out[u,s]=z
  return out
 def p32(y):
  out={}
  for (u,s),z in y.items():
   for v,t,zz in old_trace_basis(u,s):add(out,(v,t),z*zz)
  return out
 first=None;nonzero=0
 for j in range(11):
  for alpha in range(32):
   ys=[y_image(copy,j,alpha) for copy in (0,1)]
   for copy in (0,1):
    left=p32(ys[copy]);right={}
    for inp in (0,1):
     for cell,z in ys[inp].items():add(right,cell,PA[inp][copy]*z)
    for cell in sorted(set(left)|set(right)):
     delta=left.get(cell,0)-right.get(cell,0)
     if delta:
      nonzero+=1
      if first is None:first={'form_axes':list(form.TRIPLES[j]),'charge':alpha,'copy':copy,
       'output_vector':cell[0],'output_spinor':cell[1],
       'P32Y':str(left.get(cell,0)),'YPA':str(right.get(cell,0)),'difference':str(delta)}
 assert first and nonzero
 result={'schema':'direct-splitting-p04-form11-two-arrow-first-jet-commutant-v1','passed':True,
  'source_sha256':sha(SOLUTION),'x_gate_sha256':sha(XGATE),
  'gamma_source_sha256':sha(form.SOURCE),'script_sha256':sha(Path(__file__)),
  'P32_idempotence_basis_checks':352,'P_A_trace_matrix':[[str(z) for z in row] for row in PA],
  'X_full_intertwining_checked_cells':x_checks,'X_base_nonzero_cells':base_nonzero,
  'Y_first_jet_nonzero_commutator_cells':nonzero,'first_commutator_witness':first,
  'commutant_consequence':'If a Lorentz-equivariant zero-momentum old-fermion projector is a P32+b P320, the full constant X arrow forces form11 P_A=a PA+b(I-PA). The degree-one Y commutator is (a-b)(P32 Y-Y PA), and the exact nonzero witness forces a=b. Arbitrary higher momentum-degree corrections to either projector cannot cancel this first-jet residual.',
  'scope':'Frozen P04 old-fermion/form11 constant-X and momentum-linear-Y arrows only. Allows derivative-mixing corrections at positive momentum degree but does not establish full auxiliary closure, gauge-quotient descent, an old-boson commutant, or 11D irreducibility.'}
 OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'first':first,'nonzero':nonzero}))
if __name__=='__main__':main()
