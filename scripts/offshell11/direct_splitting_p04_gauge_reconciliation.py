#!/usr/bin/env python3
"""Bind the restricted form3 return canary to the archived full ten-copy gauge cancellation."""
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_mixed_y_gauge_gate as gate

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
RESTRICTED=BASE/'form3_gauge_return_restricted_v1.json'
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
FULL=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution_independent_audit.json'
OUT=BASE/'gauge_reconciliation_v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert json.loads(RESTRICTED.read_text())['passed']
 assert json.loads(FULL.read_text())['passed']
 data=json.loads(SOLUTION.read_text())
 coeff={x['irrep']:[[int(Q(v)*gate.DEN) for v in row] for row in x['coefficient_matrix']] for x in data['per_irrep']}
 eps=next(s for s in range(32) if gate.form_pair((1,2),s)==(0,1))
 assert eps==14
 cells=[(0,0,eps,1,14),(0,0,eps,3,16)]
 rows=[]
 for alpha,beta,gauge_spin,u,spin in cells:
  values={}
  for name in ('form1','form2','form3','hook1','hook2','hook3'):
   gate.COEFF={name:coeff[name]}
   values[name]=gate.vector(alpha,beta,gauge_spin)[32*u+spin]
  got,z=gate.product(gate.C,gate.G[0])[gauge_spin]
  s,w=gate.product(gate.G[0],gate.G[u])[alpha]
  values['form0']=coeff['form0'][1][0]*z*gate.ETA[u]*w if got==beta and s==spin else 0
  assert sum(values.values())==0 and values['form3']!=0
  rows.append({'cell':[alpha,beta,gauge_spin,u,spin],
    'per_irrep_integer_numerator':values,'denominator':gate.DEN,'sum':0})
 assert rows[0]['per_irrep_integer_numerator']=={'form1':-104544,'form2':-38720,'form3':-406560,'hook1':0,'hook2':511104,'hook3':38720,'form0':0}
 result={'schema':'direct-splitting-p04-gauge-interface-reconciliation-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'restricted_canary_sha256':sha(RESTRICTED),
  'full_tencopy_audit_sha256':sha(FULL),'candidate_solution_sha256':sha(SOLUTION),
  'legacy_gate_script_sha256':sha(Path(gate.__file__)),
  'selected_old_Lambda12_bilinear':'(beta,gauge_spin)=(0,14) gives (C Gamma_12)=+1; the old-gauge Lambda_12 has an extra minus sign in the typed A3 chain',
  'rows':rows,
  'consequence':'The form3-only return defect is real, but other auxiliary irreps cancel it on these two cells in the full ten-copy solution. The archived independent audit establishes all 10,485,760 transverse cells vanish. The restricted determinant is diagnostic, not a no-gauge-descent obstruction for the complete candidate.',
  'boundary':'The full ten-copy minimal gauge cycle does not certify old-boson-to-auxiliary or auxiliary-to-auxiliary closure, other gauge presentations, or a physical quotient projector.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'rows':len(rows)}))


if __name__=='__main__':main()
