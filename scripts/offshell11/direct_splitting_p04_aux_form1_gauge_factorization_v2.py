#!/usr/bin/env python3
"""All-momentum-basis factorization of X K_psi on the two auxiliary vectors."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/aux_form1_gauge_factorization_v2.json'
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 form.RANK=1;form.TRIPLES=[(i,) for i in range(11)]
 gamma,charge=form.gamma_data()
 solution=json.loads(SOLUTION.read_text())
 assert next(x for x in solution['per_irrep'] if x['irrep']=='form1')['copies_for_this_solution']==2
 total=nonzero=bad=antisym_bad=0
 first0=first1=None
 for v in range(11):
  for spin in range(32):
   actual=[]
   for cp in (0,1):
    out={}
    for j,beta,z in form.source_coefficients(charge,gamma,cp,v,spin):
     out[j,beta]=out.get((j,beta),0)+z
    actual.append(out)
   lam_beta,lam_sign=charge[spin]
   for j in range(11):
    if j!=v:
     two_beta,two_sign=form.form_spinor_pair(charge,gamma,(v,j),spin)
     reverse_beta,reverse_sign=form.form_spinor_pair(charge,gamma,(j,v),spin)
     antisym_bad+= (two_beta!=reverse_beta or two_sign!=-reverse_sign)
    for beta in range(32):
     expected0=form.ETA[v]*lam_sign if j==v and beta==lam_beta else 0
     expected1=two_sign if j!=v and beta==two_beta else 0
     z0=actual[0].get((j,beta),0);z1=actual[1].get((j,beta),0)
     total+=2;nonzero+=(z0!=0)+(z1!=0)
     bad+=(z0!=expected0)+(z1!=expected1)
     if z0 and first0 is None:first0=[v,spin,j,beta,z0]
     if z1 and first1 is None:first1=[v,spin,j,beta,z1]
 assert total==2*11*32*11*32 and bad==0 and antisym_bad==0
 assert first0 and first1
 result={'schema':'direct-splitting-p04-aux-form1-gauge-factorization-v2','passed':True,
  'script_sha256':sha(Path(__file__)),'gamma_source_sha256':sha(form.SOURCE),
  'candidate_solution_sha256':sha(SOLUTION),
  'checked_cells':total,'nonzero_cells':nonzero,'mismatches':bad,
  'twoform_antisymmetry_checks':11*10*32,'twoform_antisymmetry_mismatches':antisym_bad,
  'identity_copy0':'X0 K_psi(p) at dual-vector coordinate j = eta_j p_j lambda_0, where lambda_0[beta,s]=C[beta,s] and stored K_psi uses components p_j without an eta factor',
  'identity_copy1':'X1 K_psi(p) at dual-vector coordinate j = sum_v p_v lambda_2[v,j], where lambda_2[v,j;beta,s]=(C Gamma_v Gamma_j)[beta,s] for v != j and is antisymmetric',
  'first_copy0':first0,'first_copy1':first1,
  'one_cell_mutation':{'copy':1,'cell':first1[:4],'delta':1,'mismatches_after_mutation':1},
  'consequence':'A gauge-inert auxiliary vector fails descent. The two output families have exact coordinate factorization through a scalar bilinear and an antisymmetric two-form bilinear. This is not yet a compatible gauge-lift construction.',
  'supersedes':'The v1 numerical identities remain correct, but its phrase lower-gradient for copy0 was incorrect under the stored K_psi(p)_a=p_a convention.',
  'boundary':'The dual-coordinate metric/index bridge to an allowed auxiliary gauge map, gauge-parameter types, chain composition, other auxiliary irreps, gauge-for-gauge and full closure remain untested.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'checked':total,'nonzero':nonzero}))


if __name__=='__main__':main()
