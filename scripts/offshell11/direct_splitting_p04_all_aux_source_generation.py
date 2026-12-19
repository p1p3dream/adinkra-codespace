#!/usr/bin/env python3
"""Exact source-generation binder for the ten-copy frozen P04 auxiliary."""
import hashlib,json,sys
from itertools import combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form
import p04_aux65_composition_screen as h1
from p04_aux_hook_projector import hook
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
XGATE=ROOT/'results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json'
JOINT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/common_join_v1.json'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/all_aux_source_generation_v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 sol=json.loads(SOLUTION.read_text());blocks={x['irrep']:x for x in sol['per_irrep'] if x['copies_for_this_solution']}
 assert set(blocks)=={'form0','form1','form2','form3','hook1','hook2','hook3'}
 assert sum(x['dimension']*x['copies_for_this_solution'] for x in blocks.values())==2387
 xgate=json.loads(XGATE.read_text());assert xgate['passed']
 for k in (1,2,3):
  assert all(x['modular_rank']==2*blocks[f'form{k}']['dimension'] for x in xgate['blocks'][k-1]['full_constant_X_surjection'])
 g,c=form.gamma_data();form.RANK=0;form.TRIPLES=[()]
 scalar=list(form.source_coefficients(c,g,1,0,0))
 assert scalar==[(0,0,1)] and blocks['form0']['copies_for_this_solution']==1
 h1rows={}
 for j,b,z in h1.source_coefficients(c,g,0,0):h1rows[j,b]=h1rows.get((j,b),0)+z
 assert h1rows[0,0]==-20 and blocks['hook1']['copies_for_this_solution']==1
 h2=hook(2,0,(0,1),0,0);h3=hook(3,0,(0,1,2),0,0)
 assert h2[17]==-27 and h3[31]==-32
 assert blocks['hook2']['copies_for_this_solution']==blocks['hook3']['copies_for_this_solution']==1
 proofs={
  'form0':'results/direct_splitting_p04_aux_form0_composition_20261031/variance_canary.json',
  'form1':'results/direct_splitting_p04_aux_form1_composition_20261031/variance_canary.json',
  'form2':'results/direct_splitting_p04_aux55_composition_20261031/variance_canary.json',
  'form3':'results/direct_splitting_p04_aux165_composition_20261031/variance_canary.json',
  'hook1':'results/direct_splitting_p04_aux65_composition_20261031/variance_canary.json',
  'hook2':'results/direct_splitting_p04_aux_hook2_20261031/variance_canary.json',
  'hook3':'results/direct_splitting_p04_aux_hook3_20261031/variance_canary.json'}
 for name,path in proofs.items():
  x=json.loads((ROOT/path).read_text());assert x['passed'],name
 assert json.loads(JOINT.read_text())['XY_exact_rank']==13
 result={'schema':'direct-splitting-p04-ten-copy-constant-X-generation-v1','passed':True,
  'source_sha256':sha(SOLUTION),'x_gate_sha256':sha(XGATE),'common_join_sha256':sha(JOINT),
  'script_sha256':sha(Path(__file__)),'gamma_source_sha256':sha(form.SOURCE),
  'active_irrep_dimensions':{name:[b['dimension'],b['copies_for_this_solution']] for name,b in blocks.items()},
  'form_full_target_ranks':[22,110,330],
  'one_copy_nonzero_source_cells':{'form0':[0,0,1],'hook1':[0,0,-20],'hook2':[0,17,-27],'hook3':[0,31,-32]},
  'covariance_receipt_sha256':{name:sha(ROOT/path) for name,path in proofs.items()},
  'full_auxiliary_dimension':2387,
  'generation_argument':'Every active target irrep is distinct. Constant X is Lorentz-equivariant. The three two-copy form projections have exact full rank; each one-copy scalar/hook projection has a nonzero physical source cell and irreducible target. Semisimplicity restricts to each source isotypic, hence the combined map S_charge tensor F_old -> A_2387 is surjective over Q.',
  'projector_consequence':'For an even Lorentz-equivariant polynomial-local idempotent on the frozen F_old plus A_2387 field space commuting with all frozen X_beta and Y_alpha arrows, the form11 first-jet commutant forces P_F(0)=t I_352 with t=0 or1. Constant X surjectivity forces P_A(0)=t I_2387. The full polynomial idempotent therefore has constant rank zero or full, so it is identically zero or identity, even allowing arbitrary derivative mixing within this frozen field space.',
  'boundary':'This is a commutant of an incomplete frozen two-arrow transformation diagram, not a full SUSY representation. It does not include old bosons, gauge quotient, auxiliary closure, new fermions, changed arrows, nonpolynomial projectors or irreducibility of 11D supergravity.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'dimension':2387}))
if __name__=='__main__':main()
