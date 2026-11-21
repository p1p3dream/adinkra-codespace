#!/usr/bin/env python3
"""Compare the literal Clifford/metric bilinears and the two possible H traces.

Everything is tested with doubled integer Lorentz generators. Gamma arrays
use a mostly-plus Majorana basis; p and D carry the covector and dual-spinor
roles fixed by the flat derivative algebra.
"""
import argparse
import hashlib
import json
from pathlib import Path
import struct
from itertools import combinations

import numpy as np

from seal_vector_hook_fourform_gate import packed_gamma

V, S = 11, 32
ETA = np.array([-1]+[1]*10,dtype=np.int64)


def packed():
    raw=packed_gamma()
    entries=struct.unpack("384b",raw)
    blocks=np.zeros((12,S,S), dtype=np.int64)
    for a in range(12):
        for c in range(S):
            n=entries[a*S+c]
            blocks[a,abs(n)-1,c] = 1 if n>0 else -1
    return raw,blocks[:11],blocks[11]


def mat_rank(a,p=1073741783):
    a=a.copy()%p
    row=0
    for c in range(a.shape[1]):
        z=np.flatnonzero(a[row:,c])
        if not len(z):
            continue
        i=row+int(z[0])
        a[[row,i]]=a[[i,row]]
        a[row,c:] = a[row,c:]*pow(int(a[row,c]),-1,p)%p
        a[row+1:,c:] = (a[row+1:,c:] - a[row+1:,c,None]*a[row,c:])%p
        row+=1
        if row==a.shape[0]:
            break
    return row


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    raw, g, charge = packed()
    lower=g*ETA[:,None,None]
    eye=np.eye(S,dtype=np.int64)
    assert np.array_equal(charge@charge,-eye)
    # The actual canonical Gamma-traceless basis, ten spatial free slots.
    basis=np.zeros((V,S,320),dtype=np.int64)
    for j in range(1,V):
        t=(j-1)*S
        basis[j,:,t:t+S]=eye
        basis[0,:,t:t+S]=-(g[0]@g[j])
    trace=lambda weights,arr:sum((weights[j]@arr[j] for j in range(V)))
    assert not trace(lower,basis).any()
    dual_gamma=np.stack([charge@g0@(-charge) for g0 in lower])
    assert np.array_equal(dual_gamma,-lower.transpose(0,2,1))
    dual_basis=np.stack([charge@t for t in basis])
    assert not trace(dual_gamma,dual_basis).any()
    # Construct the projector on the dual-spinor type and verify its
    # derivation, rank, and explicit relation to the old source projector.
    dual_upper=dual_gamma*ETA[:,None,None]
    projector=np.block([
        [eye*11*(a==b)-dual_upper[a]@dual_gamma[b] for b in range(V)]
        for a in range(V)
    ])
    assert np.array_equal(projector@projector,11*projector)
    assert mat_rank(projector)==320
    assert not trace(dual_gamma,projector.reshape(V,S,V*S)).any()
    bracket=np.stack([charge@x for x in g])
    bilinear=np.stack([x@charge for x in lower])
    operations=[]
    for i,j in combinations(range(V),2):
        spin=lower[i]@lower[j]
        dual_spin=-spin.T
        vector=np.zeros((V,V),dtype=np.int64)
        vector[j,i]=-2*ETA[i]
        vector[i,j]= 2*ETA[j]
        covector=-vector.T
        delta=lambda spin,vec,sub:np.stack([spin@sub[k]+sum(vec[k,b]*sub[b]
                                                           for b in range(V)) for k in range(V)])
        assert np.array_equal(dual_spin,charge@spin@(-charge))
        assert not (spin.T@charge+charge@spin).any()
        assert not (vector.T@np.diag(ETA)+np.diag(ETA)@vector).any()
        for b in range(V):
            assert np.array_equal(spin@lower[b]-lower[b]@spin,
                                  sum(lower[c]*vector[c,b] for c in range(V)))
            assert np.array_equal(dual_spin@dual_gamma[b]-dual_gamma[b]@dual_spin,
                                  sum(dual_gamma[c]*vector[c,b] for c in range(V)))
            assert np.array_equal(dual_spin@bracket[b]+bracket[b]@dual_spin.T,
                                  sum(bracket[c]*covector[c,b] for c in range(V)))
            assert np.array_equal(dual_spin.T@bilinear[b]+bilinear[b]@dual_spin,
                                  sum(bilinear[c]*covector[b,c] for c in range(V)))
        assert not trace(lower,delta(spin,vector,basis)).any()
        assert not trace(dual_gamma,delta(dual_spin,vector,dual_basis)).any()
        assert np.array_equal(delta(dual_spin,vector,dual_basis),
                              np.stack([charge@q for q in delta(spin,vector,basis)]))
        false_trace=trace(lower,delta(dual_spin,vector,basis))
        count=np.count_nonzero(false_trace)
        rank=mat_rank(false_trace)
        if i==0:
            assert rank==32
        else:
            assert rank==0
        operations.append({"axes":[i,j],"wrong_source_trace_nonzeros":int(count),
                           "wrong_source_trace_rank":rank})
    a.output.write_text(json.dumps({
        "schema":"11d-majorana-relative-boost-dictionary-v1",
        "clifford_payload_sha256":hashlib.sha256(raw).hexdigest(),
        "generator_pairs":len(operations),
        "d_bracket_lower_spinor_matches_covector":True,
        "eq25_raised_bilinear_both_dual_spinors":True,
        "trace_on_literal_H_is_fundamental":True,
        "dual_trace_projector_rank":320,
        "wrong_source_strictly_fails_boosts":10,
        "wrong_source_rotation_failures":0,
        "all_doubled_lorentz_generators":operations,
        "scope":"Exact source and bilinear transport. The full Eq25/Eq40-to-physical-Euler assembly still needs a coherent implementation.",
    },indent=2)+"\n")
    print("55 generators, correct dual trace stable, frozen trace leakage rank 32 for all ten boosts")


if __name__=="__main__":
    main()
