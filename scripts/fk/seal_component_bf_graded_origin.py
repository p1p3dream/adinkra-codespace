#!/usr/bin/env python3
"""Check the odd BF companion's extraction, coupled origin gates, and a first-jet failure."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_bf_grade12_compression import ACTIVE, NUMERATORS
from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha


def seal(root, action, compressed):
    bind = json.loads(action.read_bytes())["inputs_sha256"]
    bridge = json.loads(compressed.read_bytes())
    assert bridge["T_denominator_for_J9_over_54"] == 108
    assert {int(k): tuple(v) for k,v in bridge["T_coefficient_numerators"].items()} == NUMERATORS
    eg = root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    qg = root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    bg = root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    fg = root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    gm = json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())["formats"]["H1760MJ1"]
    gp = root/gm["path"]
    assert sha(eg) == bind["Euler"] and sha(qg) == bind["six_FB_and_BF"]
    assert sha(bg) == bind["bosonic_homotopy"]
    assert sha(fg) == bind["fermionic_homotopy"]
    assert sha(gp) == gm["sha256"] == bridge["source_sha256"]["gamma"]
    eo, _ = header(eg, b"EQSUSYP1", "<6IQ4i")
    qo, _ = header(qg, b"QGAUGEP1", "<4IQ")
    bo, _ = header(bg, b"BOSGAUH1", "<4IQ")
    fo, _ = header(fg, b"FERMEUH1", "<6I2Q")
    kappa = np.memmap(bg, dtype="<i4", mode="r",
                      offset=bo+8*len(PAIRS)*66*B, shape=(D,len(PAIRS)))
    assert PAIRS[0] == (0,0) and kappa[0,0] == 1
    E = np.memmap(eg, dtype="<i2", mode="r", offset=eo+2*66*(B+1)**2,
                  shape=(D,F,F)).astype(np.int64)
    BF = np.memmap(qg, dtype="<i4", mode="r", offset=qo, shape=(S,B,F))
    FB6 = np.memmap(qg, dtype="<i4", mode="r", offset=qo+BF.nbytes, shape=(D,S,F,B))
    J9 = np.memmap(fg, dtype="<i2", mode="r", offset=fo+2*D*F*F, shape=(len(PAIRS),F,F))
    G = np.frombuffer(gp.read_bytes(), dtype="<i1", offset=8+2*1024*8, count=D*S*S)
    eta = [-1]+[1]*(D-1)
    G = G.reshape(D,S,S).astype(np.int64)*np.array(eta)[:,None,None]
    axes = tuple(range(D))
    dual = list(combinations(axes,2))

    # Zhat has target Lambda^2 V tensor S^vee. Its contraction has no
    # charge/carrier dimension and recovers the full old -E(p).
    w = -E.reshape(D,D,S,F)
    z = np.stack([w[i,j] for i,j in dual])
    contraction = np.zeros_like(w)
    for k,(i,j) in enumerate(dual):
        contraction[i,j] = z[k]
        contraction[j,i] = -z[k]
    assert np.array_equal(contraction,w)
    gpsi = np.eye(F,dtype=np.int64).reshape(F,D,S).transpose(1,0,2)
    noether_cells = 0
    for i in axes:
        for j in axes[i:]:
            x = E[i] @ gpsi[j]
            if i != j:
                x += E[j] @ gpsi[i]
            assert not x.any()
            noether_cells += x.size

    I = np.eye(S,dtype=np.int64)
    zero = np.zeros_like(I)

    def cliff(word):
        if len(set(word)) != len(word):
            return zero
        out = I
        for axis in word:
            out = out@G[axis]
        return out

    forms = {k:list(combinations(axes,k)) for k in (1,2)}
    carriers = [(k, form) for k in (1,2) for form in forms[k]]
    gamma = np.stack([cliff(form) for _,form in carriers])
    assert np.all(np.sum(np.abs(gamma),axis=1)==1)
    dest = np.argmax(np.abs(gamma),axis=1)
    signs = gamma[np.arange(66)[:,None],dest,np.arange(S)]

    # At origin B_a P_b and R_a V_b are tested for every ordered charge pair
    # on all one-form inputs. Sums for AA are tested on selected exact
    # nonzero supported Z_a P_b cells; the proof is the identical factors.
    oa_cells = 0
    for a in range(S):
        r = -BF[a].astype(np.int64)
        for b in range(S):
            old = BF[a][:,32*np.arange(D)[:,None]+dest[:,b]] * signs[:,b]
            new = r[:,32*np.arange(D)[:,None]+dest[:,b]] * signs[:,b]
            assert not (old+new).any()
            oa_cells += old.size
    a,b = 0,16
    selected = None
    aa_cells = 0
    # Check all AA-even ordered coefficients for a cross pair with nonzero
    # old defect Z_a P_b. In numerator units 2 there are two half terms.
    for a0,b0 in [(a,b),(b,a)]:
        for v in axes:
            cols = 32*v+dest[:,b0]
            base = z[:,dest[:,a0]][:,:,cols]*signs[:,a0][None,:,None]*signs[:,b0][None,None,:]
            half_one = -(z[:,dest[:,a0]][:,:,cols]*signs[:,a0][None,:,None])*signs[:,b0][None,None,:]
            half_two = -z[:,dest[:,a0]][:,:,cols]*(signs[:,a0][None,:,None]*signs[:,b0][None,None,:])
            assert not (2*base+half_one+half_two).any()
            aa_cells += base.size
            if selected is None and base.any():
                r,c_out,c_in = map(int,np.argwhere(base)[0])
                selected = {"charges":[a0,b0], "input_vector":v, "input_carrier":carriers[c_in],
                            "output_dual_bivector":dual[r], "output_carrier":carriers[c_out],
                            "bare_ordered_defect":int(base[r,c_out,c_in]),
                            "omit_half_path_mutation_nonzero_cells":int(np.count_nonzero(2*base+half_two))}
    assert selected

    def contract(v,form):
        if v not in form:
            return 0,()
        i = form.index(v)
        return eta[v]*(-1)**i, form[:i]+form[i+1:]

    def tnum(charge,v,k,form):
        out = []
        raise_carrier = -1 if 0 in form else 1
        for u in axes:
            a0,r = contract(v,form)
            b0,s = contract(u,form)
            c0,q = contract(v,s)
            shapes = [(eta[u]*int(u==v),form),(a0,(u,)+r),(b0,(v,)+s),(b0*c0,q),(1,(u,v)+form)]
            x = np.zeros(S,dtype=np.int64)
            for m,n in zip(ACTIVE[k],NUMERATORS[k]):
                scale,word = shapes[m]
                if scale:
                    x += raise_carrier*n*scale*cliff(word)[:,charge]
            out.append(x)
        return np.concatenate(out)

    old_boson = list(combinations_with_replacement(axes,2))+list(combinations(axes,3))
    transverse = np.array([i for i,indices in enumerate(old_boson) if 0 not in indices])
    assert len(transverse)==175
    failure = None
    # With the specified *constant* V, the even OA coefficient on A9 is
    # (B_a T_b+B_b T_a) D_B. D_B(e0) sends bivector (0,v) to vector v.
    for v in range(1,D):
        for k,form in carriers:
            r = BF[a].astype(np.int64)@tnum(b,v,k,form)+BF[b].astype(np.int64)@tnum(a,v,k,form)
            indices = transverse[np.flatnonzero(r[transverse])]
            if indices.size:
                i = int(indices[0])
                failure = {"charges":[a,b],"momentum_axis":0,"input_dual_bivector":[0,v],
                           "input_carrier":[k,form],"output_old_boson":i,
                           "residual_numerator":int(r[i]),"residual_denominator":108}
                break
        if failure:
            break
    assert failure
    v = failure["input_dual_bivector"][1]
    k, form = failure["input_carrier"]
    i = failure["output_old_boson"]
    mixed_linear = int((-BF[a].astype(np.int64)@tnum(b,v,k,form)
                        -BF[b].astype(np.int64)@tnum(a,v,k,form))[i])
    assert mixed_linear == -failure["residual_numerator"]
    # For the refined map, odd OA on the companion one-form is
    # -(F_a B_b+F_b B_a)+(J9_ab/108) E. Replay a transverse cell.
    j = S+1
    old_scaled = 2*int(FB6[0,0,j].astype(np.int64)@BF[0,:,j].astype(np.int64))
    new_scaled = int(J9[0,j].astype(np.int64)@E[0,:,j])
    odd_residual = new_scaled-18*old_scaled
    assert old_scaled == 0 and odd_residual == -108
    return {
        "schema":"11d-compressed-BF-graded-action-origin-control-v1",
        "source_sha256":{"Euler":bind["Euler"],"BF_FB6":bind["six_FB_and_BF"],
                         "boson_homotopy":bind["bosonic_homotopy"],
                         "fermion_homotopy":bind["fermionic_homotopy"],
                         "gamma":gm["sha256"],"compressed_bridge_receipt":sha(compressed)},
        "new_odd_fields_one_form_nine_form":[D*S,len(dual)*S],
        "full_generic_quotient_even_odd":[175+20*66,320+20*S],
        "universal_Zhat_contraction_cells":int(w.size),
        "actual_spinor_gauge_noether_cells":noether_cells,
        "full_ordered_even_OA_origin_cells":oa_cells,
        "ordered_even_AA_origin_cross_control_cells":aa_cells,
        "AA_origin_mutation_witness":selected,
        "uncancelled_even_OA_first_jet_cell":failure,
        "refined_V_contains_L": {
            "tested_OA_cell_cancelling_numerator":mixed_linear,
            "even_AA_translation_failure":{
                "charges":[0,0],"momentum_axis":0,"one_form_vector_slot":1,
                "carrier_grade":1,"carrier_vector_slot":0,
                "two_Q_product_coefficient":0,
                "required_translation_coefficient":2*int(kappa[0,0])},
            "odd_OA_transverse_failure":{
                "charges":[0,0],"momentum_axis":0,"input_and_output_vector_spinor_index":j,
                "residual_numerator":odd_residual,"residual_denominator":108},
            "note":"AA product vanishes by the separate exact factorization; translation is independently bound",
        },
        "scope":"factorized all-charge origin identities; not full first-jet or supersymmetry closure",
    }


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    for name in ("root","action","compressed","output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    z=seal(a.root,a.action,a.compressed)
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
    print(z["full_ordered_even_OA_origin_cells"], z["ordered_even_AA_origin_cross_control_cells"],
          z["uncancelled_even_OA_first_jet_cell"], flush=True)
