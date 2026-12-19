#!/usr/bin/env python3
"""Exact scalar-auxiliary to old-boson cross-block quotient witness."""
from __future__ import annotations
import hashlib,itertools,json,mmap,struct
from fractions import Fraction
from pathlib import Path
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import gamma_data,ETA
ROOT=Path(__file__).resolve().parents[2]
LAYOUT=json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['QGAUGEP1']
SOURCE=ROOT/LAYOUT['path']
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/aux_to_old_boson_gate.json'
SYM=list(itertools.combinations_with_replacement(range(11),2))
TRI=list(itertools.combinations(range(11),3))
BOSON_QUOT=[i for i,(a,b) in enumerate(SYM) if a>0]
BOSON_QUOT += [66+i for i,(a,b,c) in enumerate(TRI) if a>0]
assert len(BOSON_QUOT)==175

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    assert sha(SOURCE)==LAYOUT['sha256']
    d=json.loads(SOLUTION.read_text())
    scalar=next(x for x in d['per_irrep'] if x['irrep']=='form0')
    assert scalar['copies_for_this_solution']==1
    coefficient=Fraction(scalar['coefficient_matrix'][1][0]);assert coefficient==Fraction(-135,22)
    G,C=gamma_data();Y=[product(G[0],G[u]) for u in range(11)]
    off=next(a['offset'] for a in LAYOUT['arrays'] if a['name']=='BF')
    with SOURCE.open('rb') as f:
      mm=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
      def bf(alpha,b,v,s):
        cell=(alpha*231+b)*352+v*32+s
        return struct.unpack_from('<i',mm,off+4*cell)[0]
      first=None;nonzero=0;checked=0
      for alpha in range(32):
       for beta in range(alpha,32):
        for b in BOSON_QUOT:
          numerator=0
          for u in range(11):
            s,z=Y[u][beta];numerator+=bf(alpha,b,u,s)*ETA[u]*z
            s,z=Y[u][alpha];numerator+=bf(beta,b,u,s)*ETA[u]*z
          checked+=1;nonzero+=bool(numerator)
          if numerator and first is None:first=(alpha,beta,b,numerator)
      mm.close()
    assert checked==528*175 and first is not None
    alpha,beta,b,numerator=first
    result={'passed':True,'momentum':'e0 nonnull','input_auxiliary':'one scalar form0 copy, Y order0',
            'old_boson_gauge_quotient_dimension':175,'charge_pairs':528,
            'exact_quotient_cells':checked,'nonzero_quotient_cells':nonzero,
            'first_nonzero_witness':{'charge_alpha':alpha,'charge_beta':beta,
                                    'old_boson_quotient_index':b,
                                    'unit_Y_sum_integer_numerator':numerator,
                                    'actual_coefficient':str(coefficient*numerator)},
            'scalar_auxiliary_coefficient':str(coefficient),
            'pure_scalar_auxiliary_not_in_minimal_KA':'K_A scalar projection is tied to nonzero hook1 Gamma0 pivot; pure scalar basis cannot be K_A',
            'scope':'Fixed old BF and displayed scalar Y at p=e0. Nonzero old-boson gauge-quotient output obstructs auxiliary-to-old-boson cross closure without compensator/changed old laws or auxiliary quotient; not a full all-auxiliary screen.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,SOLUTION)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(first,checked,nonzero,str(coefficient*numerator))
if __name__=='__main__':main()
