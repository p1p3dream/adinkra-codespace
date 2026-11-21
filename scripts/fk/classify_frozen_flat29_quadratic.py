#!/usr/bin/env python3
"""Exact alternating-spinor prolongation for the quadratic strict flat target."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path

from classify_frozen_flat30_quadratic import (add, integer_basis, old_order, ordered, setup, trace)
from classify_frozen_flat_spinor31_quadratic import strict_polynomial_residual
from count_frozen_Maxwell_top_packet import SPIN, VECTOR, exterior, tensor
from count_frozen_physical_anchor_packets import dimension, donor
from run_frozen_flat_top_leading import load, put, sh


def roots(basis, ops):
    rows = []
    for ES, EV in ops:
        part = defaultdict(lambda: defaultdict(Q))
        for c, (form, spin) in enumerate(basis):
            for i, a in enumerate(spin):
                for b, v in ES[a].items():
                    t = (*spin[:i], b, *spin[i+1:])
                    if len(set(t)) == len(spin):
                        sg, target = ordered(t)
                        part[form, target][c] += v*sg
            for i, a in enumerate(form):
                for b, v in EV[a].items():
                    t = (*form[:i], b, *form[i+1:])
                    if len(set(t)) == len(form):
                        sg, target = ordered(t)
                        part[target, spin][c] += v*sg
        rows.extend(part.values())
    return rows


def select_slot(tensor_coeff):
    out = {}
    for (form, spin), z in tensor_coeff.items():
        for i, a in enumerate(spin):
            add(out, (form, a, (*spin[:i], *spin[i+1:])), (-1)**i*z)
    return out


def run(fixture, control31, destination, holes, max_cells=None):
    ctrl = load(control31)
    assert ctrl["fixture_sha256"] == sh(fixture)
    assert {v["irrep_dimension"]: v["strict_harmonic_residual_size"] for v in ctrl["decomposition"]} == {
        32: 0, 320: 350, 1408: 128, 3520: 0,
    }
    sw, vw, gram, P, gamma, injection, scale, ops = setup(fixture)
    space = donor(tensor(exterior(VECTOR, 3), exterior(SPIN, holes)), 0)
    def label(axes, weights):
        return tuple(sum(weights[a][k] for a in axes) for k in range(5))

    vector_weight_basis = [(q, label(q, vw)) for q in combinations(range(11), 3)]
    spin_by_weight = defaultdict(list)
    for sp in combinations(range(32), holes):
        spin_by_weight[label(sp, sw)].append(sp)

    def matching(w):
        c = old_order(w)
        return [(form, spin_by_weight.get(tuple(x-y for x, y in zip(c, v, strict=True)), ()))
                for form, v in vector_weight_basis]

    counts = {w:sum(len(spin) for _, spin in matching(w)) for w in space}
    config=dict(fixture_sha256=sh(fixture),degree31_control_sha256=sh(control31),PBW_degree=32-holes)
    pending=sorted(space.items(),key=lambda wn:counts[wn[0]])
    inventory=[dict(highest_weight=list(w),irrep_dimension=dimension(w),donor_multiplicity=n,
                    highest_weight_slot_count=counts[w]) for w,n in pending]
    total=sum(e['irrep_dimension']*e['donor_multiplicity'] for e in inventory)
    assert total==165*sum(len(a) for a in spin_by_weight.values())==165*comb(32,holes)
    if max_cells is not None:
        put(destination.with_suffix('.inventory.json'),dict(**config,donor_dimension=total,cases=inventory))
    journal=destination.with_suffix('.checkpoint.json')
    result=[]
    if max_cells is not None and journal.is_file():
        x=load(journal)
        assert x['input']==config
        result=x['decomposition']
        assert all(all(q[k]==v for k,v in s.items()) for q,s in zip(result,inventory,strict=False))
    for w, n in pending[len(result):]:
        if max_cells is not None and counts[w]>max_cells:
            break
        # The form and spin buckets both retain lexicographic order.
        basis = [(form, spins) for form, sector in matching(w) for spins in sector]
        assert len(basis) == counts[w]
        print("Starting", w, "dimension", dimension(w), "slots", len(basis), "multiplicity", n, flush=True)
        h_rank, highest = integer_basis(roots(basis, ops), len(basis))
        assert h_rank == len(basis)-n and len(highest) == n
        residual = defaultdict(dict)
        for j, highest_vector in enumerate(highest):
            coeff = {key: z for key, z in zip(basis, highest_vector, strict=True) if z}
            tr = trace(select_slot(coeff), gamma)
            col = {key: scale*z for key, z in tr.items()}
            for (_, a, spectator), z in trace(trace(tr, gamma), gamma).items():
                for (form, r), u in injection[a].items():
                    add(col, (form, r, spectator), -z*u)
            for k, z in col.items():
                residual[k][j] = Q(z)
        rank, ker = integer_basis(residual.values(), n)
        generators = []
        for x in ker:
            fields = {}
            for Z, H in zip(x, highest, strict=True):
                if Z:
                    for k, z in zip(basis, H, strict=True):
                        if z:
                            add(fields, k, Z*z)
            by = defaultdict(list)
            for (form, spin, spectator), z in select_slot(fields).items():
                by[spectator].append((form, spin, z))
            assert all(not strict_polynomial_residual(packet, gram, P) for packet in by.values())
            generators.append([[list(f), list(v), z] for (f, v), z in sorted(fields.items())])
        assert len(ker)+rank == n
        result.append({"highest_weight": list(w), "irrep_dimension": dimension(w),
                       "highest_weight_old_axes": list(old_order(w)), "donor_multiplicity": n,
                       "highest_weight_slot_count": len(basis), "projected_trace_rank": rank,
                       "strict_multiplicity": len(ker), "null_component_generators": generators})
        print("Exact", w, "projected trace rank", rank, "strict copies", len(ker), flush=True)
        if max_cells is not None:
            t=journal.with_suffix('.tmp')
            put(t,dict(input=config,decomposition=result))
            t.replace(journal)
    disposition = sum(x["irrep_dimension"]*x["strict_multiplicity"] for x in result)
    complete=len(result)==len(pending)
    if holes == 2 and complete:
        assert disposition == 31461
    destination.parent.mkdir(parents=True, exist_ok=True)
    put(destination, {"schema": "11d-quadratic-strict-flat-alternating-spin-prolongation-v1",
                      "fixture_sha256": sh(fixture), "degree31_control_sha256": sh(control31),
                      "momentum_degree": 2, "PBW_degree": 32-holes, "donor_dimension": total,
                      "projected_trace_normalization": scale, "decomposition": result,
                      "strict_quadratic_dimension": disposition if complete else None,
                      "verified_target_dimension_lower_bound": disposition,
                      "complete_target_classification":complete,
                      "cases_completed":len(result),"total_dominant_cases":len(pending),
                      "scope": ("Complete independent strict flat target at this pure PBW and momentum grade. "
                                if complete else "Only the independently checked highest-weight sectors. ")
                               +"No general frozen source lift is inferred."})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("control31", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("--holes", type=int, choices=(2, 3, 4, 5), default=3)
    p.add_argument("--max-cells", type=int)
    run(**vars(p.parse_args()))
