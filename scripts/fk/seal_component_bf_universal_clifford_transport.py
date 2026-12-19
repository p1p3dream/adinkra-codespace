#!/usr/bin/env python3
"""Transport the literal universal BF return to the complete real Clifford carrier."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha
from seal_component_bf_grade12_compression import ACTIVE, GRADES


def seal(root, universal, compressed):
    udata, cdata = (json.loads(p.read_bytes()) for p in (universal, compressed))
    usrc, csrc = (d["source_sha256"] for d in (udata, cdata))
    assert usrc["fermionic_homotopy"] == csrc["J9"]
    assert usrc["six_FB_and_BF"] == csrc["BF_FB6"]
    assert usrc["base_action_receipt"] == csrc["base_action_receipt"]
    assert udata["exact_pre_E_gram_cells"] == cdata["full_352_coordinate_pre_Euler_cells"] == len(PAIRS)*F*F
    files = json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gp = root/files["formats"]["H1760MJ1"]["path"]
    jpath = root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    qpath = root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(gp) == csrc["gamma"] and sha(jpath) == csrc["J9"]
    assert sha(qpath) == csrc["BF_FB6"]
    jo, _ = header(jpath, b"FERMEUH1", "<6I2Q")
    qo, _ = header(qpath, b"QGAUGEP1", "<4IQ")
    j9 = np.memmap(jpath, dtype="<i2", mode="r", offset=jo+2*D*F*F, shape=(len(PAIRS),F,F))
    bf = np.memmap(qpath, dtype="<i4", mode="r", offset=qo, shape=(S,B,F))
    idx = {pair:i for i,pair in enumerate(PAIRS)}
    all_a = np.arange(S)
    indices = [tuple(idx[tuple(sorted((a,b)))] for a in range(S)) for b in range(S)]
    gamma = np.frombuffer(gp.read_bytes(), dtype="i1", offset=8+2*1024*8, count=D*S*S)
    eta = [-1]+[1]*(D-1)
    g = gamma.reshape(D,S,S).astype(np.int64)*np.array(eta)[:,None,None]

    @lru_cache(None)
    def word(axes):
        mat = np.eye(S, dtype=np.int64)
        if len(set(axes)) != len(axes):
            return np.zeros_like(mat)
        for i in axes:
            mat = mat@g[i]
        return mat

    axes = [I for k in GRADES for I in combinations(range(D),k)]
    # Rows of A.T, exactly the matrix coefficients of real gamma words.
    change = np.vstack([word(I).ravel() for I in axes])
    assert change.shape == (S*S,S*S)
    assert (np.abs(change).reshape(S*S,S,S).sum(axis=1)==1).all()
    assert (np.abs(change).reshape(S*S,S,S).sum(axis=2)==1).all()
    # BLAS products sum integer 0,1,-1 with an absolute bound of 1024,
    # so every partial sum and product is exact in binary64.
    gram = change.astype(np.float64)@change.astype(np.float64).T
    assert np.array_equal(gram, S*np.eye(S*S))
    volume = word(tuple(range(D)))
    assert np.array_equal(volume,volume[0,0]*np.eye(S)) and abs(volume[0,0])==1
    chart = {I:(np.argmax(np.abs(word(I)),axis=0),None) for I in axes}
    chart = {I:(loc,word(I)[loc,all_a]) for I,(loc,_) in chart.items()}

    def contract(i, I):
        if i not in I:
            return 0, ()
        j=I.index(i)
        return eta[i]*(-1)**j, I[:j]+I[j+1:]

    @lru_cache(None)
    def patterns(u,v,I):
        cu,ru=contract(u,I)
        cv,rv=contract(v,I)
        cvu,rvu=contract(v,ru)
        scale = -1 if 0 in I else 1
        terms = [(eta[u]*int(u==v), I), (cv,(u,)+rv), (cu,(v,)+ru),
                 (cu*cvu,rvu), (1,(u,v)+I)]
        return [scale*terms[m][0]*word(terms[m][1]) for m in ACTIVE[len(I)]]

    def dual_numerator(u,v,I,b,r):
        loc,sign=chart[I]
        return int(sign@j9[indices[b],S*v+loc,S*u+r].astype(np.int64))

    coefficients,controls=[],[]
    for k in GRADES:
        I=tuple(range(1,k+1))
        o=k+1
        slots={0:(o,o),4:(o,o+1)}
        if k:
            slots.update({1:(o,I[0]),2:(I[0],o)})
        if k>=2:
            slots[3]=(I[0],I[1])
        coeff=[]
        for pos,m in enumerate(ACTIVE[k]):
            u,v=slots[m]
            values=patterns(u,v,I)
            assert [i for i,t in enumerate(values) if t.any()]==[pos]
            b=0
            r=int(np.flatnonzero(values[pos][:,b])[0])
            n=dual_numerator(u,v,I,b,r)
            denom=S*int(values[pos][r,b])
            c=Fraction(n,denom)
            coeff.append(c)
            controls.append({"carrier":I,"pattern":m+1,"u_v_charge_output":[u,v,b,r],
                             "dual_projection_numerator":n,"dual_projection_denominator":denom})
        coefficients.append(coeff)
    assert len(controls)==26
    design=Matrix.hstack(*(Matrix(rows) for rows in cdata["complete_sample_design_by_grade"]))
    vals=Matrix([x for group in coefficients for x in group])
    target=Matrix(cdata["sample_J9_targets"])
    # T is normalized by 216, while the target is J9/54.
    assert design*vals==4*target
    assert design.rank()==11 and len(vals)-design.rank()==15

    # Literal non-isolating samples, including each grade with a timelike
    # carrier basis element, detect loss of the dual Lorentz signs.
    requested=set()
    for k in GRADES:
        I=tuple(range(k))
        for u,v in [(0,0),(1,0),(0,1),(k,k),(k,k+1)]:
            requested.add((u,v,I))
    for i,I in enumerate(axes):
        requested.add((i%D,(7*i+1)%D,I))
    mismatches=0
    literal=0
    # Use exact rational coefficient clearing even if a later chart differs.
    denom=int(np.lcm.reduce([v.denominator for row in coefficients for v in row]))
    for u,v,I in sorted(requested):
        k=len(I)
        signs=patterns(u,v,I)
        reconstructed=sum((int(denom*c)*s for c,s in zip(coefficients[k],signs)),
                          np.zeros((S,S),dtype=np.int64))
        loc,sign=chart[I]
        probes=(0,5,17,31)
        for b in probes:
            projection=sign@j9[np.array(indices[b]),S*v+loc,S*u:S*(u+1)].astype(np.int64)
            assert np.array_equal(S*reconstructed[:,b],denom*projection),(u,v,I,b)
            if 0 in I:
                mismatches+=int(np.count_nonzero(-S*reconstructed[:,b]-denom*projection))
            literal+=S
    assert mismatches

    # Diagonal origin mixed closure is independent of T. In every grade
    # a unit-normalized constant return has a literal nonzero old output.
    mixed = []
    for k in GRADES:
        I=tuple(range(1,k+1))
        loc,sign=chart[I]
        a=0
        r=int(loc[a])
        block=2*int(sign[a])*bf[a,:,r::S]
        out,v=map(int,np.argwhere(block)[0])
        mixed.append({"grade":k,"charge":a,"carrier_axes":I,"one_form_axis":v,
                      "old_boson_output":out,"diagonal_OA_at_origin":int(block[out,v])})
    return {
        "schema":"11d-universal-BF-real-Clifford-transport-v1",
        "source_sha256":{"universal":sha(universal),"compressed":sha(compressed),
                         "gamma":sha(gp),"J9":sha(jpath),"BF_FB6":sha(qpath)},
        "real_change_of_basis_gram_cells":int(gram.size),
        "real_volume_sign":int(volume[0,0]),
        "coefficient_denominator":216,
        "universal_T_coefficients_by_grade":[[str(x) for x in group] for group in coefficients],
        "isolating_controls":controls,
        "transport_literal_crosscheck_cells":literal,
        "missing_timelike_dual_sign_mutation_cells":mismatches,
        "complete_OO_coefficient_rank":int(design.rank()),
        "complete_OO_coefficient_affine_nullity":int(len(vals)-design.rank()),
        "mixed_origin_exclusions_without_odd_auxiliary":mixed,
        "full_identity_basis":"covariance of independently all-cell-matched canonical J9, canonical End evaluation/currying, exact complete 26-column invariant space",
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for arg in ("root","universal","compressed","output"):
        p.add_argument(arg,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.universal,a.compressed)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["universal_T_coefficients_by_grade"],z["transport_literal_crosscheck_cells"],
          z["missing_timelike_dual_sign_mutation_cells"])
