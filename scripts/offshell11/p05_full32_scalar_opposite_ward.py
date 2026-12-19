#!/usr/bin/env python3
"""Raw scalar PBW opposite-normalizer phases on the full 2 x 120 isotype."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def adapted_clifford(root):
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
    path=root/layout["path"]
    assert sha(path)==layout["sha256"]
    g=np.fromfile(path,dtype="i1",count=11*32*32,offset=16392).astype(np.int64).reshape(11,32,32)
    J,G=g[0],g[1:]
    I=np.eye(32,dtype=np.int64)
    T=J@G[0]
    assert np.array_equal(T,T.T) and np.array_equal(T@T,I)
    assert np.array_equal(T@J@T,-J)
    for j,A in enumerate(G):
        assert np.array_equal(T@A@T,(-1 if j==0 else 1)*A)
    # T is a literal signed permutation on Majorana columns. Select a real
    # integral orthogonal basis for its + subspace, no eigensolver.
    e,seen=[],set()
    for i in range(32):
        if i in seen: continue
        j=int(np.flatnonzero(T[:,i])[0])
        seen.update((i,j))
        if i==j and T[i,i]<0: continue
        e.append(I[:,i] if i==j else I[:,i]+T[:,i])
    E=np.stack(e,axis=1)
    F=J@E
    assert E.shape==F.shape==(32,16)
    W=E.T@E
    assert np.array_equal(W,np.diag(W.diagonal()))
    assert not (E.T@F).any()
    assert np.array_equal(F.T@F,W)
    U=E-1j*F
    assert np.array_equal(J@U,1j*U)
    assert np.array_equal(T@U.conj(),U)
    assert np.array_equal(U.conj().T@U,2*W)

    pairs,triples=list(combinations(range(16),2)),list(combinations(range(10),3))
    # phi(q wedge r)_ijk = q^T gamma_i gamma_j gamma_k r.
    # Numerical type only stores small Gaussian integers exactly.
    B=np.array([(U.T@G[i]@G[j]@G[k]@U)[tuple(zip(*pairs))] for i,j,k in triples])
    assert (np.abs(B)<2**8).all()
    assert np.array_equal(B.real,np.rint(B.real)) and np.array_equal(B.imag,np.rint(B.imag))
    norm2=2*W.diagonal()
    filt=np.array([16//(norm2[i]*norm2[j]) for i,j in pairs],dtype=np.int64)
    assert all(a*norm2[i]*norm2[j]==16 for a,(i,j) in zip(filt,pairs))
    prod=(B*filt)@B.conj().T
    value=int(prod[0,0].real)
    assert value>0 and value%16==0
    assert np.array_equal(prod,value*np.eye(120,dtype=np.int64))
    tau=np.array([(-1 if i==0 else 1) for i,j,k in triples])
    assert np.array_equal(B,tau[:,None]*B.conj())
    return {
        "gamma_sha256":layout["sha256"],
        "normalizer_real_charge_matrix":"T=J gamma_1; spin lift iT",
        "phi_norm_square_scalar":value//16,
        "phi_reflection_conjugation_entries":int(B.size),
        "natural_reflection_signature_on_120":[int((tau==1).sum()),int((tau==-1).sum())],
    }


def phase_audit():
    # S=f0 ... f15 with f_j=i(epsilon_j-iota_j), applied rightmost first.
    def s(word):
        z,phase=word,1
        for j in reversed(range(16)):
            occ=(z>>j)&1
            phase*=1j*(-1 if (occ+(z&((1<<j)-1)).bit_count())%2 else 1)
            z^=1<<j
        return z,phase
    for degree in (0,2,14,16):
        for I in combinations(range(16),degree):
            v=sum(1<<j for j in I)
            z,c=s(v)
            assert z==v^65535 and c==(-1)**sum(I)
            assert s(z)==(v,c)
    for k in range(33):
        par=(-1)**k
        # E converts (P Q_-)^T to Q_+ on both insertion and deletion.
        ey=(-1)**(k*(k+1)//2)
        if k<32:
            assert par*(-1)**((k+1)*(k+2)//2)*ey==-1
        if k:
            assert par*(-1)**((k-1)*k//2)*ey==1
        # E g = phase * wedge(T); g=i^k wedge(T). Formal symmetry uses P.
        assert ey*1j**k==(1 if not k%2 else -1j)
    X=np.array([[0,1],[1,0]],dtype=np.int64)
    j=np.array([[1,0],[0,-1]],dtype=np.int64)
    U=np.array([[1,1j],[1,-1j]])  # sqrt(2) times the real fixed frame
    assert np.array_equal(X@U.conj(),U)
    assert np.array_equal(U.conj().T@X@U,2*j)
    assert np.array_equal(X@X.conj()@X,X)
    assert not np.array_equal(X@j.conj()@X,j)
    assert np.array_equal(X.T@X@X,X)
    return {
        "normalizer_on_right_120_copies":[[0,1],[1,0]],
        "common_factor_of_normalizer":"natural spatial reflection on Lambda^3 of the 10",
        "reality_on_right_120_copies":"exchange followed by complex conjugation",
        "formal_ward_reversion":"E_k=(-1)^(k(k+1)/2); K_+=E G in the real PBW frame",
        "formal_endpoint_constraint":"G_C=G_C^T on normalized complex degree coordinates; real symmetric solutions G_C=a I+b X",
        "chosen_real_split_multiplicity_form_complex":[[0,1],[1,0]],
        "chosen_real_split_multiplicity_form_real":[[1,0],[0,-1]],
    }


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    char=p05/"p05_full32_rest_character-20261202.json"
    iso=p05/"p05_full32_scalar_isotype-20261203.json"
    c,s=(json.loads(p.read_text()) for p in (char,iso))
    assert sha(char)==s["character_sha"]
    assert s["unique_casimir_21"]==[[0,[2,2,2,0,0],2,120]]
    found={tuple(r[0]):r[1] for rows in c["full_decomposition"] for r in rows}
    assert found[(2,2,2,0,0)]==2 and (4,0,0,0,0) not in found and (2,0,0,0,0) not in found
    return {
        "schema":"p05-full32-scalar-two-120-opposite-ward-v1",
        "scope":"Raw scalar PBW opposite normalized rest fibres, both copies of real 120 together; no old embedding or regular null projection.",
        "input_isotype_sha256":sha(iso),
        "normalized_round_trip":phase_audit(),
        "clifford_phase_pin":adapted_clifford(root),
    }


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(ap.parse_args().root),indent=2,sort_keys=True))
