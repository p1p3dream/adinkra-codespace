#!/usr/bin/env python3
"""Primitive scalar normal-trait pairs, via right active Clifford volume."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from math import prod
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def determinant(a):
    a=[[int(v) for v in row] for row in a]
    d=1
    sign=1
    for k in range(len(a)-1):
        r=next(i for i in range(k,len(a)) if a[i][k])
        if r!=k:
            a[r],a[k]=a[k],a[r]
            sign=-sign
        pivot=a[k][k]
        for r in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                z=pivot*a[r][j]-a[r][k]*a[k][j]
                assert z%d==0
                a[r][j]=z//d
        d=pivot
    return sign*a[-1][-1]


def product(x,y):
    """Clifford product of ordered positive unit mode words."""
    sign=sum((x>>(j+1)).bit_count() for j in range(32) if y>>j&1)
    return x^y,(-1)**sign


def build(root):
    docs=root/"docs/11d-offshell-work"
    p05=docs/"P05"
    norm=p05/"p05_full32_scalar_opposite_ward-20261203.json"
    receipt=json.loads(norm.read_text())
    assert sha(norm)=="0a02fb8bc5df7a09c81ab0561079906467a2d28888b5b8d92f6b9d56786c7fe1"
    lp=json.loads((docs/"P00/legacy-layouts.json").read_text())["formats"]
    gp=root/lp["H1760MJ1"]["path"]
    tp=root/lp["BOSGAUH1"]["path"]
    hashes={k:sha(p) for k,p in (("gamma",gp),("translation",tp),("opposite_ward",norm))}
    assert hashes["gamma"]==lp["H1760MJ1"]["sha256"]==receipt["clifford_phase_pin"]["gamma_sha256"]
    assert hashes["translation"]==lp["BOSGAUH1"]["sha256"]
    g=np.fromfile(gp,dtype="i1",count=11*32*32,offset=16392).astype(np.int64).reshape(11,32,32)
    J,G=g[0],g[1:]
    I=np.eye(32,dtype=np.int64)
    T=J@G[0]
    pairs=list(combinations_with_replacement(range(32),2))
    tr=np.fromfile(tp,dtype="<i4",offset=lp["BOSGAUH1"]["arrays"][1]["offset"],count=2*len(pairs))
    tr=tr.reshape(2,len(pairs))
    assert np.array_equal(tr[0],[int(a==b) for a,b in pairs])
    assert np.array_equal(tr[1],[-T[a,b] for a,b in pairs])
    # Thus use k=(e_0-e_1)/2 and l=(e_0+e_1)/2. The T-positive charge
    # coordinates are active and the T-negative metric is exactly s^4.
    e,seen=[],set()
    for i in range(32):
        if i in seen:
            continue
        j=int(np.flatnonzero(T[:,i])[0])
        seen.update((i,j))
        if i==j and T[i,i]<0:
            continue
        e.append(I[:,i] if i==j else I[:,i]+T[:,i])
    E=np.stack(e,axis=1)
    F=J@E
    W=(E.T@E).diagonal()
    O=np.column_stack((E,F))
    det=determinant(O)
    abs_det=prod(int(w) for w in W)
    assert abs(det)==abs_det
    orientation=det//abs_det
    U=E-1j*F
    assert np.array_equal(U.conj().T@U,2*np.diag(W))

    # Active and radical unit volumes in the actual adapted order.
    ae=(1<<16)-1
    rf=ae<<16
    vol=(1<<32)-1
    assert product(ae,rf)==product(rf,ae)==(vol,1)
    assert product(ae,ae)==product(rf,rf)==(0,1)
    assert product(vol,rf)==(ae,1)
    odd=1
    ae_desc,c=product(odd,ae)
    vol_desc,d=product(odd,vol)
    assert (ae_desc,c)==(ae^1,1) and (vol_desc,d)==(vol^1,1)
    for word in (0,ae,rf,vol,odd,ae_desc,vol_desc):
        assert ((word>>16).bit_count()==(product(word,ae)[0]>>16).bit_count())

    tests=[]
    fock_pairs=list(combinations(range(16),2))
    for sector,ijk in ((84,(1,2,3)),(36,(0,1,2))):
        i,j,k=ijk
        B=U.T@G[i]@G[j]@G[k]@U
        weighted=sum(Q(int(B[a,b].real)**2+int(B[a,b].imag)**2,4*int(W[a])*int(W[b]))
                     for a,b in fock_pairs)
        assert weighted==8  # U_2=A^dagger / sqrt(8) is unit.
        eta=1 if 0 not in ijk else -1
        assert all(B[a,b]==eta*B[a,b].conjugate() for a,b in fock_pairs)
        n2=sum(int(B[a,b]!=0) for a,b in fock_pairs)
        # x=P_u+P_Ru has rank 2 and omega=+1 on its even Fock states.
        # Trace/n is the PBW Euclidean norm, since unit words are orthonormal.
        c0=Q(2,1<<16)
        for descendant,Wplus,Wminus in ((False,0,ae),(True,odd,ae_desc)):
            deg=Wminus.bit_count()
            reversion=(-1)**(deg*(deg+1)//2)
            assert reversion==1
            assert (Wplus>>16).bit_count()==(Wminus>>16).bit_count()==0
            assert product(Wminus,rf)==(Wplus^vol,1)
            tests.append({
                "right_reflection_sector":sector,
                "ordered_spatial_unit_polarization":[i+1,j+1,k+1],
                "degree2_fock_support":n2,
                "active_charge_descendant":descendant,
                "right_action_sector_sign_in_adapted_volume":eta,
                "primitive_plus_PBW_coefficient":str(c0),
                "primitive_minus_PBW_coefficient":str(eta*c0),
                "primitive_plus_word_mask":Wplus,
                "primitive_minus_word_mask":Wminus,
                "normalized_pair_coefficient":str(c0),
                "normalized_pair_order_in_s":32,
                "order_in_s_to_the_fourth":8,
            })
    return {
        "schema":"p05-full32-scalar-normal-trait-pair-v1",
        "scope":"Berezin-normalized actual regular test lifts in individual reflection sectors; no assertion on cross-sector saturation or the physical Euler kernel",
        "input_sha256":hashes,
        "normal_trait":"k+s^4 l; k=(e0-e1)/2, l=(e0+e1)/2, no common extra normal scalar",
        "theta_weights_active_radical":[0,2],
        "adapted_basis_orientation_in_archive":orientation,
        "right_Berezin_symbol_on_sector":"orientation * sector_sign * R_active_volume",
        "Berezin_transport_determinant_order_in_s":32,
        "tests":tests,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
