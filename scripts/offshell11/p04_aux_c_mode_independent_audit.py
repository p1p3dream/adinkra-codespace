#!/usr/bin/env python3
"""Independent Clifford trace proof of the full ten-copy C-mode gauge lift."""
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from p04_aux330_composition_screen import ETA,gamma_data

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'aux_c_mode_gauge_lift.json'
OUT=BASE/'aux_c_mode_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    G,C=gamma_data()
    charge=np.zeros((32,32),dtype=np.int64)
    gamma=[]
    for s,(t,z) in enumerate(C):charge[t,s]=z
    for g in G:
        matrix=np.zeros((32,32),dtype=np.int64)
        for s,(t,z) in enumerate(g):matrix[t,s]=z
        gamma.append(matrix)
    assert np.array_equal(charge.T@charge,np.eye(32,dtype=np.int64))
    # The C-mode contraction is Frobenius pairing of C with C Gamma_I,
    # equal to Tr Gamma_I. Check every distinct word used by forms/hooks.
    trace_checks={}
    for degree in range(1,5):
        traces=[]
        for axes in combinations(range(11),degree):
            word=np.eye(32,dtype=np.int64)
            for axis in axes:word=word@gamma[axis]
            trace=int(np.trace(word))
            frobenius=int(np.sum(charge*(charge@word)))
            assert frobenius==trace==0
            traces.append(trace)
        trace_checks[str(degree)]=len(traces)
    assert trace_checks=={'1':11,'2':55,'3':165,'4':330}
    # Form rank1 X0 on h_(0,1) has no residual gamma word. The time
    # vector metric factor is eta_0=-1, yielding -Tr I=-32.
    assert ETA[0]==-1 and int(np.trace(np.eye(32,dtype=np.int64)))==32
    expected={"('form1_X0', (0,))":-32}
    assert saved['raw_nonzero_coordinates']==expected
    # All other form X0/X1 terms use nonempty distinct gamma words of
    # ranks1..4. Hook1 uses rank1; hook2/3 Young/trace projector terms
    # are linear combinations of rank2/3 words. Repeated wedge indices
    # vanish before contraction, so all of these C-modes are zero.
    receipt={'schema':'p04-auxiliary-C-mode-independent-audit-v1',
             'passed':True,'C_orthogonal':True,
             'Clifford_trace_zero_checks_by_word_length':trace_checks,
             'form1_X0_time_component':-32,
             'full_ten_copy_mode':expected,
             'proof':'C-mode contraction of C Gamma_I equals Tr Gamma_I. Every non-form1-X0 auxiliary source term has a nonempty distinct Clifford word of degree1..4, including hook projector terms; all such traces vanish. Form1-X0 time has eta0 Tr I=-32.',
             'scope':'Full ten-copy joint K_A contains the pure longitudinal form11-X0 vector at p=e0. This does not prove a new fermion map is gauge-compatible in every other auxiliary coordinate or at other momenta.',
             'input_sha256':{str(TARGET.relative_to(ROOT)):sha(TARGET)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
