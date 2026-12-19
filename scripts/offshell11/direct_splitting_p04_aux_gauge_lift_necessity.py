#!/usr/bin/env python3
"""Exact first-slice rank forcing a nontrivial auxiliary gauge lift."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/aux_gauge_lift_necessity_v1.json'
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
GAUGE=ROOT/'docs/11d-offshell-work/P00/gauge-normalization.md'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 blocks={x['irrep']:x for x in json.loads(SOLUTION.read_text())['per_irrep']}
 assert blocks['form1']['copies_for_this_solution']==2
 form.RANK=1;form.TRIPLES=[(i,) for i in range(11)]
 gamma,charge=form.gamma_data()
 # K_psi(e0) epsilon_s = psi_(v=0,s). Project constant X onto
 # auxiliary form1 copy0, form index 0, retaining all charge rows.
 matrix=[[0]*32 for _ in range(32)]
 for spin in range(32):
  rows=list(form.source_coefficients(charge,gamma,0,0,spin))
  for j,beta,z in rows:
   if j==0:matrix[beta][spin]+=z
 assert all(sum(z!=0 for z in row)==1 for row in matrix)
 assert all(sum(matrix[beta][s]!=0 for beta in range(32))==1 for s in range(32))
 perm=[next(beta for beta in range(32) if matrix[beta][s]) for s in range(32)]
 sign=1
 for i in range(32):
  for j in range(i+1,32):
   if perm[i]>perm[j]:sign=-sign
 for s,beta in enumerate(perm):sign*=matrix[beta][s]
 assert abs(sign)==1
 result={'schema':'direct-splitting-p04-aux-gauge-lift-necessity-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'gamma_source_sha256':sha(form.SOURCE),
  'candidate_solution_sha256':sha(SOLUTION),'old_gauge_normalization_sha256':sha(GAUGE),
  'momentum_axis':0,'old_gauge_input':'K_psi(e0) epsilon_s = psi_(0,s)',
  'auxiliary_output':'form1 copy0, form index0, all32 supercharge-charge coordinates beta',
  'matrix_size':[32,32],'nonzero_entries':32,'column_to_row':perm,
  'signed_entries':[matrix[perm[s]][s] for s in range(32)],'determinant':sign,
  'one_entry_mutation':{'column':0,'row':perm[0],'delta':1,'new_entry':matrix[perm[0]][0]+1,'monomial_unit_check_after_mutation':False},
  'consequence':'If the auxiliary bosons are declared gauge-inert, X K_psi(e0) cannot descend: this displayed form1 component has exact rank32. Any compatible enlarged gauge presentation must absorb this 32-dimensional image at this fixed momentum/charge-output slice.',
  'boundary':'This is a necessary gauge-lift interface, not proof that no auxiliary gauge lift exists. It does not test the archived candidate gauge coefficients, global momentum, closure or a physical quotient projector.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'determinant':sign}))


if __name__=='__main__':main()
