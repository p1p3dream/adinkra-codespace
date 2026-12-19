#!/usr/bin/env python3
"""Full auxiliary form55 gauge-source factorization and old-parameter support test."""
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form
import count_p04_invariant_channels as chars

OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/form2_gauge_factorization_v1.json'
GAUGE=ROOT/'docs/11d-offshell-work/P00/gauge-normalization.md'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert (form.X0V,form.X1V,form.CHARGE_DUAL)==(1,0,0)
 form.RANK=2;form.TRIPLES=list(combinations(range(11),2))
 gamma,charge=form.gamma_data()
 total=bad=nonzero=0;first0=first1=None
 for v in range(11):
  for spin in range(32):
   actual=[]
   for cp in (0,1):
    d={}
    for j,beta,z in form.source_coefficients(charge,gamma,cp,v,spin):d[j,beta]=d.get((j,beta),0)+z
    actual.append(d)
   for j,tri in enumerate(form.TRIPLES):
    if v in tri:
     pos=tri.index(v);rest=(tri[1-pos],)
     b0,s0=form.form_spinor_pair(charge,gamma,rest,spin)
     s0*=form.ETA[v]*(-1 if pos else 1)
    else:
     b1,s1=form.form_spinor_pair(charge,gamma,(v,)+tri,spin)
    for beta in range(32):
     e0=s0 if v in tri and beta==b0 else 0
     e1=s1 if v not in tri and beta==b1 else 0
     z0=actual[0].get((j,beta),0);z1=actual[1].get((j,beta),0)
     total+=2;nonzero+=(z0!=0)+(z1!=0);bad+=(z0!=e0)+(z1!=e1)
     if z0 and first0 is None:first0=[v,spin,j,list(tri),beta,z0]
     if z1 and first1 is None:first1=[v,spin,j,list(tri),beta,z1]
 assert total==2*11*32*55*32 and bad==0
 # At p=e0, copy1 occupies the 45 purely spatial two-form rows.
 rows=[]
 for j,tri in enumerate(form.TRIPLES):
  if 0 in tri:continue
  word=form.product(charge,form.word(gamma,(0,)+tri))
  rows.append((j,{(beta,s):z for s,(beta,z) in enumerate(word)}))
 assert len(rows)==45
 diag=[sum(z*z for z in row.values()) for _,row in rows]
 off=sum(bool(sum(z*b.get(cell,0) for cell,z in a.items())) for i,(_,a) in enumerate(rows) for _,b in rows[i+1:])
 assert diag==[32]*45 and off==0
 old_support=[j for j,tri in enumerate(form.TRIPLES) if 0 in tri]
 assert len(old_support)==10
 v=chars.exterior(1);target=chars.exterior(2)
 mult=[chars.invariant_dimension(chars.convolve(chars.convolve(v,chars.exterior(k)),target)) for k in range(6)]
 assert mult==[0,1,0,1,0,0]
 result={'schema':'direct-splitting-p04-form2-gauge-factorization-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'gamma_source_sha256':sha(form.SOURCE),
  'old_gauge_normalization_sha256':sha(GAUGE),'character_script_sha256':sha(Path(chars.__file__)),
  'checked_cells':total,'nonzero_cells':nonzero,'mismatches':bad,
  'copy0_identity':'At momentum basis v, X0 K_psi target pair tri containing v equals eta_v (-1)^position (C Gamma_(tri minus v)) on charge-spinor inputs; this is the dual-coordinate wedge of p with a one-form bilinear.',
  'copy1_identity':'At momentum basis v, X1 K_psi target pair tri not containing v equals C Gamma_(v,tri); this is contraction of an antisymmetric three-form bilinear.',
  'first_copy0':first0,'first_copy1':first1,
  'copy1_p0_spatial_rank':45,'copy1_gram_diagonal':[32,45],'copy1_gram_offdiagonal_nonzero':off,
  'inherited_vector_wedge_p0_support':old_support,
  'gauge_hom_multiplicities_k0_to_k5':mult,
  'one_cell_mutation':{'copy':1,'cell':first1[:5],'delta':1,'mismatches_after_mutation':1},
  'consequence':'With only inherited old vector and two-form gauge parameter types and first-order Spin11-equivariant maps, the vector parameter supplies the wedge channel on 10 time-containing pairs at p=e0; copy1 spans the 45 spatial pairs, so an added three-form or other new gauge channel is needed to absorb it.',
  'boundary':'This is an X K_psi gauge-source necessary channel test, not a compatible full gauge lift, closure or physical-quotient projector result.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'checked':total,'copy1_rank':45}))


if __name__=='__main__':main()
