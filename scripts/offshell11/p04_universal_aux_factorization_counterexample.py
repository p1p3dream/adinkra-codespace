#!/usr/bin/env python3
"""Exact preflight for the universal degree-(0,1) auxiliary factorization."""

import hashlib
import itertools
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import gamma_data, word

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P04/charge-channels-20261030"
OUT=ROOT/"results/direct_splitting_p04_universal_aux_factorization_20261031/receipt.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def dimension_b5(weight):
    rho=(Fraction(9,2),Fraction(7,2),Fraction(5,2),Fraction(3,2),Fraction(1,2))
    shifted=[Fraction(w)+r for w,r in zip(weight,rho)]
    out=Fraction(1)
    for i in range(5):
        out*=shifted[i]/rho[i]
        for j in range(i+1,5):
            out*=(shifted[i]**2-shifted[j]**2)/(rho[i]**2-rho[j]**2)
    assert out.denominator==1
    return int(out)


def main():
    gamma,charge=gamma_data()
    symmetric_counts={}
    for degree in (1,2,5):
        count=0
        for axes in itertools.combinations(range(11),degree):
            matrix=product(charge,word(gamma,axes))
            for col,(row,sign) in enumerate(matrix):
                assert matrix[row]==(col,sign)
            count+=1
        symmetric_counts[str(degree)]=count
    assert symmetric_counts=={"1":11,"2":55,"5":462}
    quotient=json.loads((BASE/"final-degree1-quotient.json").read_text())
    frozen=json.loads((BASE/"frozen-defect-multiplicity.json").read_text())
    full=json.loads((BASE/"p04-full-descent.json").read_text())
    assert full["passed"] and full["modes"][0]["bad_cells"]==0
    q1=quotient["groups"][0]
    assert q1["charge_form_degree"]==1
    numerator=[int(x) for x in q1["frozen_numerator_quotient_coordinates"]]
    lam=Fraction(numerator[0]+numerator[1],32)
    assert lam==Fraction(-405,16)
    kernel=[[Fraction(x) for x in row] for row in q1["kernel_basis_in_37_map_coordinates"]]
    coords=[Fraction(int(x),32) for x in q1["frozen_numerator_kernel_coordinates"]]
    reconstructed=[sum(coords[i]*kernel[i][j] for i in range(len(coords))) for j in range(10)]
    direct=[Fraction(int(x),32) for x in frozen["groups"][0]["frozen_numerator_coordinates"]]
    assert reconstructed==direct
    hook_dims=[]
    for k in range(1,6):
        highest=(2,)+(1,)*(k-1)+(0,)*(5-k)
        dim=dimension_b5(highest)
        predicted=11*comb(11,k)-comb(11,k-1)-comb(11,k+1)
        assert dim==predicted
        hook_dims.append(dim)
    assert hook_dims==[65,429,1430,3003,4290]
    types={"scalar":1,"vector":11,"two_form":55,"three_form":165,
           "four_form":330,"five_form":462,
           **{f"hook_{k}":dim for k,dim in enumerate(hook_dims,1)}}
    multiplicities={"scalar":1,"vector":2,"two_form":2,"three_form":2,
                    "four_form":2,"five_form":2,
                    **{f"hook_{k}":1 for k in range(1,6)}}
    assert sum(types[key]*multiplicities[key] for key in types)==32*11*32==11264
    result={
        "schema":"p04-universal-aux-degree01-factorization-preflight-v1",
        "symmetric_charge_form_counts":symmetric_counts,
        "frozen_q1_quotient_first_two_numerators":numerator[:2],
        "lambda_frozen":str(lam),
        "frozen_exact_kernel_reconstruction":True,
        "full_gauge_descent_baseline_bad_cells":full["modes"][0]["bad_cells"],
        "universal_aux_module":"A=S tensor F_old, F_old=V tensor S",
        "universal_aux_dimension":11264,
        "irreducible_dimensions":types,
        "irreducible_multiplicities":multiplicities,
        "factorization_identity":"X_beta(f)=e_beta tensor f; Y_alpha(p)(e_beta tensor f)=16 T_alpha_beta(p)f; (Y_alpha X_beta+Y_beta X_alpha)/32=T_alpha_beta for symmetric T.",
        "logical_consequence":"A universal lambda-zero identity across all degree-(0,1) bosonic auxiliary irreps is false for raw Lorentz-equivariant compositions. At least one irreducible summand contributes nonzero lambda before individual gauge-descent restrictions.",
        "scope":"No assertion that X descends individually through old gauge, that this auxiliary meets size or locality requirements beyond degree zero/one, that all supercharges close, or that an off-shell action exists.",
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in [BASE/"final-degree1-quotient.json",BASE/"frozen-defect-multiplicity.json",BASE/"p04-full-descent.json"]}
    }
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
