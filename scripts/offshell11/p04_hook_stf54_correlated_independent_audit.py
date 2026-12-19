#!/usr/bin/env python3
"""Independent frozen-BF separator for degree-zero and degree-one STF54 graph terms."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as old_y
from p04_hook_gauge_extension_rank import new54_columns

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PRIMARY=BASE/'hook_stf54_correlated_gauge_screen.json'
OUT=BASE/'hook_stf54_correlated_independent_audit.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_word(factors,order):
    action=gate.IDENTITY
    for item in order:action=product(action,factors[item])
    return action


def main():
    primary=json.loads(PRIMARY.read_text());assert primary['passed']
    layout=json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['QGAUGEP1']
    bf=np.memmap(ROOT/layout['path'],dtype='<i4',mode='r',offset=layout['arrays'][0]['offset'],shape=(32,231,352))
    metric_row=bf[0,29].astype(np.int64)
    hook2=next(new54_columns())
    values=[]
    for order in gate.HOOK_ORDERS:
        y=np.zeros(352,dtype=np.int64)
        for (i,a,b),coefficient in hook2.items():
            factors={'A':gate.word(gate.G,(a,b)),'p':gate.G[0],'i':gate.G[i],'u':None}
            for u in range(11):
                factors['u']=gate.G[u]
                target,sign=gamma_word(factors,order)[0]
                y[32*u+target]+=coefficient*gate.ETA[u]*gate.ETA[i]*gate.ETA[a]*gate.ETA[b]*sign
        values.append(int(metric_row@y))
    assert values==[0,60,60,-60]
    frozen=sum(int(160*c)*v for c,v in zip(old_y.OLD_COEFF,values))
    assert frozen==5040
    hook1=[]
    for order in gate.H1_ORDERS:
        y=np.zeros(352,dtype=np.int64)
        for a,b in ((1,2),(2,1)):
            factors={'a':gate.G[a],'b':gate.G[b],'p':gate.G[0],'u':None}
            for u in range(11):
                factors['u']=gate.G[u]
                target,sign=gamma_word(factors,order)[0]
                y[32*u+target]+=gate.ETA[u]*gate.ETA[a]*gate.ETA[b]*sign
        hook1.append(int(metric_row@y))
    assert len(hook1)==24 and not any(hook1)
    assert values==primary['hook2_four_order_values']
    assert hook1==primary['hook1_24_order_values']
    receipt={'schema':'p04-hook-stf54-correlated-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),
             'direct_hook2_four_word_BF_h_2_10':values,
             'direct_hook1_24_word_BF_h_2_10':hook1,
             'frozen_hook2_numerator_over_160':frozen,
             'representation_preflight':'V tensor STF2_0 V = V_11 + hook_429 + STF3_275; only the hook_429 degree-one source remains in the original ten-copy A on the transverse STF54 input, while degree-zero STF2_0 can feed hook1.',
             'scope':'Direct old-BF row replay with independently composed gamma words for the isolated STF54 gauge parameter h_(1,2), all four hook2 and all24 hook1 return orders. The standard V⊗65 decomposition gives the bounded degree(0,1) correlation list. It excludes cancellation of this single old metric quotient cell only in original ten-copy support with frozen BF; higher-degree maps, 275 compensator, new gauge graphs and changed laws remain open.',
             'input_sha256':{str((ROOT/layout['path']).relative_to(ROOT)):sha(ROOT/layout['path'])}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),values,frozen)


if __name__=='__main__':main()
