#!/usr/bin/env python3
"""Audit Clifford scale and complex highest-weight kernel in the paired metric no-go."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def build(root):
    docs = root / "docs/11d-offshell-work"
    lp = json.loads((docs / "P00/legacy-layouts.json").read_text())["formats"]
    paths = {k:root/lp[k]["path"] for k in ("BOSGAUH1","H1760MJ1")}
    digests = {k:sha(p) for k,p in paths.items()}
    assert all(digests[k] == lp[k]["sha256"] for k in paths)

    # Archived symmetric bracket convention: (Q_a Q_b + Q_b Q_a)/2.
    pairs = list(combinations_with_replacement(range(32),2))
    k = np.fromfile(paths["BOSGAUH1"], dtype="<i4",
                    offset=lp["BOSGAUH1"]["arrays"][1]["offset"], count=len(pairs))
    assert np.array_equal(k,[int(a==b) for a,b in pairs])

    g = np.fromfile(paths["H1760MJ1"], dtype="i1", offset=8+2*32*32*8,
                    count=11*32*32).astype(np.int64).reshape(11,32,32)
    J, G = g[0], g[1:]
    I = np.eye(32,dtype=np.int64)
    assert np.array_equal(J.T@J,I)
    volume = I.copy()
    for A in G:
        assert np.array_equal(A.T,A)
        assert np.array_equal(A@J+J@A,0*I)
        volume = volume @ A
    assert np.array_equal(volume,J)
    for j,l in combinations_with_replacement(range(10),2):
        assert np.array_equal(G[j]@G[l]+G[l]@G[j], 2*int(j==l)*I)
    H = G[0]@G[1]
    # Check ker(gamma_1+i gamma_2) is the +i eigenspace of H via
    # M^dagger M=2(I+iH) and trace H=0; all entries Gaussian integers.
    M = G[0]+1j*G[1]
    assert np.array_equal(M.conj().T@M,2*(I+1j*H))
    assert np.array_equal(H@H,-I) and np.trace(H)==0
    assert np.array_equal(H@M-M@H,2j*M)

    sw = [w for w in product((-1,1),repeat=5) if w.count(-1)%2==0]
    filled = [i for i,w in enumerate(sw) if w[0]==1]
    empty = [i for i,w in enumerate(sw) if w[0]==-1]
    assert len(filled)==len(empty)==8
    # Charge kernel: first-positive weights on BOTH polarizations. Creation
    # requires filled indices; contraction at the dual first-negative modes
    # requires empty indices. Each mask is consequently fixed.
    top = tuple(sum(sw[i][j] for i in filled) for j in range(5))
    assert top==(8,0,0,0,0)  # doubled D5 weights
    max_set = [i for i,w in enumerate(sw) if w[0]>0]
    assert max_set==filled and all(sw[i][0]<0 for i in empty)
    # Hence first weight coordinate 8 is attained only by the same Fock
    # vector. Positive-root raising maps involving e1 raise that coordinate;
    # all other positive-root raising maps preserve it and change the weight.
    met = (4,0,0,0,0)
    req = tuple(a-b for a,b in zip(met,top))
    coroots = [req[j]-req[j+1] for j in range(4)]+[req[3]+req[4]]
    assert coroots[0]==-4 and not any(coroots[1:])
    return {
        "schema":"p05-paired-metric-highest-no-go-audit-v1",
        "scope":"Same Ward-isometric compression, invariant definite sign blocks with both ordinary traceless metric and RS embedded entirely positive",
        "input_sha256":digests,
        "archived_time_translation_gram_entries":len(pairs),
        "normalization":"Q(q)^2=||q||^2 at normalized future e0",
        "charge_annihilator_dimension":len(filled)+len(empty),
        "forced_fock_occupied_mode_weights_doubled":[sw[i] for i in filled],
        "forced_fock_empty_mode_weights_doubled":[sw[i] for i in empty],
        "common_fock_kernel_dimension":1,
        "common_fock_kernel_degree":len(filled),
        "common_fock_kernel_weight_doubled":top,
        "required_multiplicity_highest_weight_doubled":req,
        "required_coroot_pairings_doubled":coroots,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
