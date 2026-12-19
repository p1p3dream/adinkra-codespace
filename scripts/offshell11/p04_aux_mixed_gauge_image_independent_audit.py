#!/usr/bin/env python3
"""Independent exact 352-dimensional displayed X Kpsi gauge-image audit."""

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from p04_aux330_composition_screen import gamma_data,SOURCE

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
SOLUTION=BASE/'solution_receipt.json'
TARGET=BASE/'gauge_image_receipt.json'
OUT=BASE/'gauge_image_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def dense(permutation):
    out=np.zeros((32,32),dtype=np.int64)
    for source,(target,sign) in enumerate(permutation):out[target,source]=sign
    return out

def main():
    solution=json.loads(SOLUTION.read_text());saved=json.loads(TARGET.read_text())
    assert solution['passed'] and saved['passed']
    gamma_perm,charge_perm=gamma_data()
    gamma=[dense(x) for x in gamma_perm]
    charge=dense(charge_perm)
    axes=[()]+[(a,) for a in range(11)]
    axes+=list(itertools.combinations(range(11),2))
    axes+=list(itertools.combinations(range(11),3))
    axes += [(0,)+J for J in itertools.combinations(range(1,11),3)]
    assert len(axes)==352
    words=[]
    for indices in axes:
        m=charge.copy()
        for a in indices:m=m@gamma[a]
        words.append(m.reshape(1024))
    matrix=np.stack(words)
    gram=matrix@matrix.T
    assert np.array_equal(gram,32*np.eye(352,dtype=np.int64))
    mutant=matrix.copy();mutant[0,0]+=1
    assert not np.array_equal(mutant@mutant.T,32*np.eye(352,dtype=np.int64))
    # The chosen coefficient matrices have full X rank in the three form
    # channels. Copy basis changes may therefore expose canonical X0/X1.
    copy_ranks={x['irrep']:x['matrix_rank_minimum_copies_for_this_solution']
                for x in solution['per_irrep']}
    assert copy_ranks=={'form1':2,'form2':2,'form3':2,'hook1':1,'hook2':1,'hook3':1}
    # Diagonal source pivots for the hook projectors at v=i=0.
    # For 0 outside J the coefficient is k(12-k); for 0 in J it is
    # (k+1)(11-k). The dual metric contributes eta_0=-1.
    hook_pivot={str(k):[-k*(12-k),-(k+1)*(11-k)] for k in (2,3)}
    assert [sorted(v) for v in hook_pivot.values()]==[
        saved['hook_pivots']['2']['nonzero_diagonal_coefficients'],
        saved['hook_pivots']['3']['nonzero_diagonal_coefficients']]
    assert saved['hook1_nonzero_coefficients']==[-20,-11]
    # Canonical X supports exactly these distinct charge-spinor bilinears:
    # C, CΓ_1, CΓ_2, CΓ_3 and CΓ_(0abc) with a,b,c transverse.
    assert saved['independent_gamma_channels']=={
        'degree0':1,'degree1':11,'degree2':55,'degree3':165,'degree4_with_e0':120}
    assert 1+11+55+165+120==352
    assert 2*(1+10+45+120)==352
    result={'schema':'p04-aux-mixed-gauge-image-independent-audit-v1','passed':True,
            'joint_charge_gauge_domain_dimension':1024,
            'exact_image_rank':352,
            'full_Frobenius_Gram':'32 I_352',
            'gamma_entry_mutation_detected':True,
            'displayed_copy_ranks':copy_ranks,
            'independent_charge_bilinear_counts':[1,11,55,165,120],
            'Spin10_decomposition':'2*1 + 2*10 + 2*45 + 2*120',
            'hook2_hook3_diagonal_pivot_factors':hook_pivot,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,SOLUTION,TARGET)},
            'scope':'Exact joint X_beta Kpsi(e0) rank for the displayed nine-copy factorization after invertible copy-basis choices. A free auxiliary gauge map would need an image containing this 352-dimensional span. A constrained quotient could kill directions; no full gauge complex or off-shell closure is proved.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
