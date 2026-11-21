#!/usr/bin/env python3
"""Exhaustive exact p=e0 minimal-aux-gauge descent for alternative 10-copy P04 fit."""
from __future__ import annotations
import hashlib,json,struct
from fractions import Fraction
from pathlib import Path
from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate
ROOT=Path(__file__).resolve().parents[2]
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    d=json.loads(SOLUTION.read_text())
    coeff={x['irrep']:[[int(Fraction(v)*gate.DEN) for v in row] for row in x['coefficient_matrix']]
           for x in d['per_irrep']}
    assert all(name not in coeff or not any(any(row) for row in coeff[name]) for name in ('form4','form5','hook4','hook5'))
    gate.COEFF={name:coeff[name] for name in ('form1','form2','form3','hook1','hook2','hook3')}
    scalar=coeff['form0'][1][0]
    assert scalar and sum(bool(z) for row in coeff['form0'] for z in row)==1
    C0=product(gate.C,gate.G[0])
    actions=[product(gate.G[0],gate.G[u]) for u in range(11)]
    digest=hashlib.sha256();checked=0;longitudinal_support=0;longitudinal_max=0
    first_bad=None
    for alpha in range(32):
      for beta in range(32):
       for eps in range(32):
        out=gate.vector(alpha,beta,eps)
        got,z=C0[eps]
        if got==beta:
          for u in range(11):
            s,w=actions[u][alpha]
            out[32*u+s]+=scalar*z*gate.ETA[u]*w
        for u in range(1,11):
          for s in range(32):
            x=out[32*u+s]
            if x and first_bad is None:first_bad=(alpha,beta,eps,u,s,x)
            checked+=1
        for s in range(32):
          x=out[s];longitudinal_support+=bool(x);longitudinal_max=max(longitudinal_max,abs(x))
          digest.update(struct.pack('<q',x))
    assert first_bad is None,first_bad
    assert checked==32*32*32*10*32
    # Mutating the one scalar-return coefficient creates a transverse output.
    alpha=beta=eps=0;u=1
    got,z=C0[eps];assert got==beta
    s,w=actions[u][alpha]
    assert z*gate.ETA[u]*w
    result={'passed':True,'momentum':'e0 nonnull','charge_gauge_triplets':32**3,
            'transverse_exact_cells':checked,'all_transverse_zero':True,
            'longitudinal_nonzero_cells':longitudinal_support,'longitudinal_max_abs_integer_numerator':longitudinal_max,
            'longitudinal_output_sha256':digest.hexdigest(),
            'scalar_return_integer_numerator':scalar,'scalar_one_coefficient_mutation_detected':True,
            'common_coefficient_denominator':gate.DEN,
            'scope':'Exact all-charge/all-gauge-spinor p=e0 test of Y_alpha X_beta Kpsi into fixed old psi gauge for the alternative ten-copy coefficient matrix. Lorentz covariance transports to nonnull orbit; global p-polynomial and full Q closure remain separate.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOLUTION,ROOT/'scripts/offshell11/p04_aux_mixed_y_gauge_gate.py')}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(checked,longitudinal_support,longitudinal_max)
if __name__=='__main__':main()
