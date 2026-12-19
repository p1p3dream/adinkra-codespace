#!/usr/bin/env python3
"""Check the exact missing Rarita fraction and construct its null A3 tail."""

import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import PIN, accum, exterior_gamma, q_quad, signed_comp
from replay_frozen_full_null_physical_lift import (
    PARITY, PLAN_SHA, compile_plan, exact_A, quotient_A, quotient_psi,
    read_trial_coefficients,
)
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import metric_trials, paths, physical_fields


def int_exact(q):
    assert q.denominator == 1
    return int(q)


def active_rotation_casimir(results):
    """Verify the active Fock module contains no Spin(9) vector copy."""
    wire = (results/"physical-fk-unchanged-descendant-prolongation-20261119"
            /"global-translation-20261119.json")
    assert sha(wire) == PIN
    data = json.loads(wire.read_bytes())
    g, t = data["gamma_columns"], data["translation_i_coefficients"]
    assert all(sum(t[i][j][:2]) == 2*int(i == j and i >= 16)
               for i,j in product(range(32),repeat=2))

    def mul_sign(a,b):
        return (-1)**sum((b & ((1<<k)-1)).bit_count() for k in range(16) if a>>k&1)

    gram = {}
    for j,k in combinations(range(2,11),2):
        block = signed_comp(g[j],g[k])[16:]
        q = q_quad([(a-16,c) for a,c in block])
        for (a,c),(b,d) in product(q.items(),repeat=2):
            accum(gram,a^b,-c*d*mul_sign(a,b))
    # The Spin(9) infinitesimal lift is q^T Gamma_j Gamma_k q / 8.
    assert gram == {0:64*18}
    return {
        "input_gamma_bracket_sha256":PIN,
        "exact_spin9_quadratic_casimir_on_active_Clifford_module":18,
        "quadratic_casimir_of_transverse_vector_9":8,
        "radical_socle_b_cannot_contain_an_invariant":True,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--frozen-source-trial", type=Path)
    a = p.parse_args()
    ks = paths(a.results)
    data = {k: json.loads(path.read_bytes()) for k, path in ks.items()}
    h, A, v = physical_fields(ks, data)
    cl = data["clifford"]
    g = [tuple(map(tuple, x)) for x in cl["gamma_columns"]]
    base = lcm(*(x.denominator for bank in (A, v) for frame in bank
                 for z in frame.values() for x in z))
    # The 28 clears the -15/14 Clifford-wedge inverse and the factor of
    # two in the radical-to-active slash.
    scale = 28 * base
    forms = sorted(sum(1 << x for x in axes) for axes in combinations(range(11),3))
    form_index = {m: j for j,m in enumerate(forms)}
    a16 = np.zeros((165, 256, 2), dtype=np.int64)
    expected_psi = np.zeros((320, 256, 2), dtype=np.int64)
    tail = np.zeros((165, 16, 256, 2), dtype=np.int64)
    rad = {}
    for d,(s,sign) in enumerate(cl["C_inverse_columns"]):
        assert g[0][s][0] == g[1][s][0]
        dst = g[0][s][0]
        coef = sign*(g[0][s][1]+g[1][s][1])
        if d < 16:
            assert coef == 0
        else:
            assert coef in (-2,2) and dst not in rad
            rad[dst] = (d-16, coef)
    assert len(rad) == 16
    for f,(af,vf) in enumerate(zip(A,v,strict=True)):
        for mask,z in af.items():
            assert mask & 3 == 0
            a16[form_index[mask],f] = [int_exact(scale*x) for x in z]
        for k,z in vf.items():
            assert k//32 >= 1 and k%32 in rad
            # quotient_psi produces 540 times psi in D/sqrt(i) units.
            expected_psi[k,f] = [int_exact(-1080*scale*x) for x in z]
        for comp in range(2):
            wave = {((1 << (k//32+1)), k%32): -2*vv[comp]
                    for k,vv in vf.items() if vv[comp]}
            assert not exterior_gamma(g, wave, axes=range(2,11))
            # P T9(nabla C) = - T9(P nabla C) = (15/2) psi.
            desired = exterior_gamma(g, wave, wedge=True, axes=range(2,11))
            for (mask,s),value in desired.items():
                missing,c = rad[s]
                # Radical multiplication supplies this active-word parity.
                entry = int_exact(-Q(15,14)*value*scale*int(PARITY[f])/c)
                tail[form_index[mask | 1],missing,f,comp] = entry
                tail[form_index[mask | 2],missing,f,comp] = entry

    z15=np.zeros_like(tail)
    z16=np.zeros_like(a16)
    b=max(int(np.max(np.abs(x))) for x in (a16,expected_psi,tail))
    assert b < 2**56
    _,model_only,b0 = quotient_psi(cl,forms,z15,a16)
    assert 12*max(b,b0) < 2**63
    assert np.array_equal(12*model_only,7*expected_psi)
    _,flat_A = quotient_A(forms,tail)
    assert not flat_A.any() and tail.any()
    lower,correction,b1 = quotient_psi(cl,forms,tail,z16)
    assert not lower.any()
    assert 12*max(b,b1) < 2**63
    assert np.array_equal(12*correction,5*expected_psi)
    _,both,b2 = quotient_psi(cl,forms,tail,a16)
    assert np.array_equal(both, expected_psi)

    out = {
        "schema": "11d-frozen-physical-null-lower-A3-gauge-tail-v1",
        "physical_fixture_sha256": {k: sha(p) for k,p in ks.items()},
        "top_only_no_lift":active_rotation_casimir(a.results),
        "retained_Rarita_fraction_from_pure_transverse_top_A3":"7/12",
        "necessary_Rarita_fraction_from_null_gauge_tail":"5/12",
        "pure_top_Rarita_quotient_cells": int(model_only.size//2),
        "tail_lower_degree_Rarita_quotient_cells": int(lower.size//2),
        "tail_lower_degree_A3_quotient_cells": int(flat_A.size//2),
        "combined_Rarita_quotient_cells": int(both.size//2),
        "nonzero_degree_15_tail_cells": int(np.count_nonzero(np.any(tail!=0,axis=-1))),
        "largest_integer_trace_bound": max(b0,b1,b2),
        "tail_equation": "P nabla C = -(15/14) W9 psi_phys on the degree-16 radical word",
        "note": "A3 potential-level tail, not a new lift from the frozen 77-domain; the earlier independently verified full-null source supplies the same physical curls."
    }
    if a.frozen_source_trial is not None:
        trial = json.loads(a.frozen_source_trial.read_bytes())
        assert trial["input_sha256"] == {k: sha(f) for k,f in ks.items()}
        numerators,den = read_trial_coefficients(trial["first_radical_deficit_trial"])
        q15,q16,bank,trial_scale,_,labels,_,_ = metric_trials(a.results,data,h,A)
        total_input = sum(abs(int(x)) for x in numerators)
        for z in (q15,q16,bank):
            assert int(np.max(np.abs(z)))*total_input < 2**63
        for z in (q15,q16):
            assert not np.einsum("...jp,j->...p",z,numerators,optimize=False).any()
        H = np.einsum("...jp,j->...p",bank,numerators,optimize=False)
        plan = a.results/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
        assert sha(plan) == PLAN_SHA
        terms = compile_plan(cl,plan.read_bytes(),labels)
        (literal15,literal16),word_bound = exact_A(H,forms,terms)
        print({"actual_strict_source_terms":len(terms)},flush=True)
        _, literal_flat15 = quotient_A(forms,literal15)
        m, literal_chart16 = quotient_A(forms,literal16)
        assert not literal_flat15.any()
        assert not literal15[[form_index[x] for x in forms if x&3==3]].any()
        assert not literal16[[form_index[x] for x in forms if x&3==3]].any()
        # The archived input removes a common minus sign; its A and psi
        # must both have the corresponding negative target normalization.
        expected_chart16 = np.zeros_like(literal_chart16)
        imap = {k:j for j,k in enumerate(m)}
        expected_source = np.zeros_like(expected_psi)
        for f,(af,vf) in enumerate(zip(A,v,strict=True)):
            for mask,z in af.items():
                expected_chart16[imap[mask],f] = [int_exact(-den*trial_scale*x) for x in z]
            for k,z in vf.items():
                expected_source[k,f] = [int_exact(1080*den*trial_scale*x) for x in z]
        assert np.array_equal(literal_chart16,expected_chart16)
        residual16, only_top, trace_top = quotient_psi(cl,forms,z15,literal16)
        residual15, only_tail, trace_tail = quotient_psi(cl,forms,literal15,z16)
        assert not residual16.any() and not residual15.any()
        assert 12*max(trace_tail,trace_top) < 2**63
        assert np.array_equal(12*only_top,7*expected_source)
        assert np.array_equal(12*only_tail,5*expected_source)
        assert np.array_equal(only_top+only_tail,expected_source)
        out["actual_frozen_source_trial"] = {
            "normalization_receipt_sha256":sha(a.frozen_source_trial),
            "strict_A3_plan_sha256":PLAN_SHA,"ordered_terms":len(terms),
            "lower_and_upper_null_axis_b_sectors_are_zero":True,
            "lower_metric_and_matter_curvatures_zero":True,
            "literal_upper_Rarita_fraction":"7/12",
            "literal_lower_A3_tail_Rarita_fraction":"5/12",
            "integer_bounds":{"strict_word":word_bound,"top_trace":trace_top,"tail_trace":trace_tail},
        }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
