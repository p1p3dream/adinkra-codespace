#!/usr/bin/env python3
"""Exact modular lower bound on transverse Y K_A(e0) image dimension."""
from __future__ import annotations
import hashlib,json,random,struct
from pathlib import Path
import p04_aux_mixed_y_gauge_gate as gate
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_rank.json'

def insert(v,basis,p):
    a=[x%p for x in v]
    for pivot,row in basis.items():
      q=a[pivot]
      if q:
       a=[(x-q*y)%p for x,y in zip(a,row)]
    pivot=next((i for i,x in enumerate(a) if x),None)
    if pivot is None:return False
    q=pow(a[pivot],-1,p)
    basis[pivot]=[(x*q)%p for x in a]
    return True

def main():
    rng=random.Random(2026103101)
    basis={};triples=[];maxdraw=4000;p=65521
    for draw in range(maxdraw):
      alpha,beta,eps=rng.randrange(32),rng.randrange(32),rng.randrange(32)
      if alpha==beta:continue
      v=gate.vector(alpha,beta,eps)[32:]
      if insert(v,basis,p):
        triples.append((alpha,beta,eps))
        if len(basis)==320:break
    assert len(basis)==320
    second={};symmetric_checks=0;digest=hashlib.sha256()
    for alpha,beta,eps in triples:
      v=gate.vector(alpha,beta,eps)[32:]
      w=gate.vector(beta,alpha,eps)[32:]
      assert all(a+b==0 for a,b in zip(v,w))
      symmetric_checks+=320
      assert insert(v,second,65519)
      for value in v:digest.update(struct.pack('<q',value))
    assert len(second)==320
    first_vector=list(gate.vector(*triples[0])[32:])
    mutated=list(first_vector)
    first=next(i for i,x in enumerate(mutated) if x)
    mutated[first]+=1
    baseline=hashlib.sha256();control=hashlib.sha256()
    for value in first_vector:baseline.update(struct.pack('<q',value))
    for value in mutated:control.update(struct.pack('<q',value))
    assert control.digest()!=baseline.digest()
    result={'passed':True,'rank_mod_65521':len(basis),'rank_mod_65519':len(second),
            'ambient_transverse_dimension':320,
            'pivots':sorted(basis),'independent_input_triples':triples,
            'random_seed':2026103101,'draws_used':draw+1,
            'symmetric_transverse_zero_checks':symmetric_checks,
            'selected_output_sha256':digest.hexdigest(),
            'one_cell_output_mutation_detected':True,
            'scope':'Modular rank320 plus exact ambient upper320 proves rational rank320 if passed. Uses sampled charge/gauge input triples but all selected columns are exact.',
            'source_sha256':hashlib.sha256((ROOT/'scripts/offshell11/p04_aux_mixed_y_gauge_gate.py').read_bytes()).hexdigest()}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(len(basis),draw+1)
if __name__=='__main__':main()
