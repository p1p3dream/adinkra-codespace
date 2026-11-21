#!/usr/bin/env python3
"""Independent exact all-charge replay of the W1760+W320 gauge kernel."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_aux65_composition_screen import ETA, gamma_data
from p04_hook_gauge_extension_rank import old_columns,new54_columns
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_w1760_275_gauge_minor_independent_audit import insert_sparse,reduce_sparse
import p04_w1760_275_low_slice as w

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PRIMARY=BASE/'w1760_w320_275_gauge_kernel.json'
PREVIOUS=BASE/'w1760_275_gauge_minor_independent_audit.json'
OUT=BASE/'w1760_w320_275_gauge_kernel_independent_audit.json'
G,_=gamma_data()


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def source320(T,alpha):
    out=np.zeros(352,dtype=np.int64)
    for u in range(11):
        for b in range(11):
            coefficient=int(T[u,0,b])*ETA[b]
            if coefficient:
                target,sign=G[b][alpha]
                out[32*u+target]+=coefficient*sign
    trace=np.zeros(32,dtype=np.int64)
    for u in range(11):
        for spin in np.flatnonzero(out[32*u:32*(u+1)]):
            target,sign=G[u][int(spin)]
            trace[target]+=ETA[u]*int(out[32*u+spin])*sign
    assert not np.any(trace)
    return out


@lru_cache(maxsize=None)
def hook_column(beta,v,spin):
    return {key:value for key in COORDS if (value:=H(*key,v,spin).get(beta,0))}


def return320(psi,beta):
    out={}
    for field in np.flatnonzero(psi):
        v,spin=divmod(int(field),32)
        for key,value in hook_column(beta,v,spin).items():
            out[key]=out.get(key,0)+int(psi[field])*value
            if not out[key]:del out[key]
    return out


def combine(a,b,c):
    out={}
    for source,factor in ((a,1),(b,-1),(c,-3)):
        for key,value in source.items():
            out[key]=out.get(key,0)+factor*value
            if not out[key]:del out[key]
    return out


def main():
    primary=json.loads(PRIMARY.read_text())
    previous=json.loads(PREVIOUS.read_text())
    assert primary['passed'] and previous['passed']
    basis={}
    for col in old_columns():insert_sparse(col,basis,Fraction)
    assert len(basis)==55
    for col in new54_columns():insert_sparse(col,basis,Fraction)
    assert len(basis)==109
    cases=(('offdiagonal_h12',{(1,2):1}),
           ('diagonal_h11_minus_h1010',{(1,1):1,(10,10):-1}))
    counts=[];raw_terms=0;mutation=False
    for name,h in cases:
        T=w.tensor275({0:1},h)
        row=[]
        for alpha in range(32):
            chi0=w.source275(T,{0:1},alpha,0)
            chi1=w.source275(T,{0:1},alpha,1)
            psi=source320(T,alpha)
            for beta in range(32):
                pieces=[w.return_hook(chi0,beta),w.return_hook(chi1,beta),return320(psi,beta)]
                result=combine(*pieces)
                raw_terms+=len(result)
                assert not reduce_sparse(result,basis,Fraction),(name,alpha,beta)
                if name=='offdiagonal_h12' and alpha==0 and beta in (0,1):
                    target=65 if beta==0 else 66
                    row.append([str(reduce_sparse(piece,basis,Fraction).get(target,0)) for piece in pieces])
                    mutant=dict(result)
                    for key,value in pieces[2].items():
                        mutant[key]=mutant.get(key,0)+value
                        if not mutant[key]:del mutant[key]
                    mutation |= bool(reduce_sparse(mutant,basis,Fraction))
        counts.append({'source':name,'charge_pairs':1024,'two_rows':row})
    assert raw_terms==primary['raw_combined_return_terms']==3584
    assert mutation
    assert counts[0]['two_rows']==primary['samples'][0]['nonnull_two_row_values_U0_U1_W320']
    a,b,c=[Fraction(x) for x in counts[0]['two_rows'][0]]
    d,e,f=[Fraction(x) for x in counts[0]['two_rows'][1]]
    assert a*e-b*d==31200 and a-b-3*c==d-e-3*f==0
    receipt={'schema':'p04-w1760-w320-275-gauge-kernel-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),'previous_one_copy_minor_sha256':sha(PREVIOUS),
             'gauge_rank_e0':len(basis),'cases':counts,
             'all_2048_charge_pair_returns_gauge_valued':True,
             'combined_raw_return_terms':raw_terms,
             'two_source_minor':str(a*e-b*d),
             'unique_displayed_kernel_coefficients':[1,-1,-3],
             'W320_minus_one_mutation_detected':mutation,
             'scope':'Independent W320 gamma-traceless source and hook return assembly, Fraction quotient reduction on all2048 charge pairs for two STF54 controls, exact 2x3 quotient kernel and mutation. Spin10 irreducibility extends the e0 result only if each displayed source/return and the graph gauge module are equivariant. Full fermion-gauge descent, A-A and Q closure remain open.',
             'input_sha256':{str(PRIMARY.relative_to(ROOT)):sha(PRIMARY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),raw_terms,counts[0]['two_rows'])


if __name__=='__main__':main()
