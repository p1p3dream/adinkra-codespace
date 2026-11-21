#!/usr/bin/env python3
"""Exact E3 H4 tensor Lambda3 physical pairing for grade-16 q5 20100."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade18_q4_20010_longitudinal_export import V, field_step, field_combine, field_pair, fifth
from p06_grade20_q3_20100_longitudinal_export import rank_kernel


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
WEIGHT = (3,1,1,0,0)


def wt(index: int) -> tuple[int, ...]:
    v = V[index]
    return tuple((1 if v == j else -1 if v == -j else 0) for j in range(1,6))


def monomial_weight(sym: tuple[int,...], wedge: tuple[int,...]) -> tuple[int,...]:
    return tuple(sum(wt(i)[a] for i in sym+wedge) for a in range(5))


def primitive(v: list[Fraction]) -> list[int]:
    den = math.lcm(*(x.denominator for x in v))
    ints = [int(x*den) for x in v]
    g = math.gcd(*ints)
    return [x//g for x in ints]


def harmonic_trace(state: dict[tuple[tuple[int,...],tuple[int,...]], int]) -> dict:
    out = defaultdict(int)
    for (sym,wedge),value in state.items():
        for a in range(len(sym)):
            for b in range(a+1,len(sym)):
                i,j = sym[a],sym[b]
                inverse_metric = 1 if i == j == 5 else 2 if i != 5 and j == 10-i else 0
                if inverse_metric:
                    remain = tuple(x for k,x in enumerate(sym) if k not in (a,b))
                    out[(remain,wedge)] += inverse_metric*value
    return {k:v for k,v in out.items() if v}


def main() -> None:
    basis = [(sym,wedge)
             for sym in itertools.combinations_with_replacement(range(11),4)
             for wedge in itertools.combinations(range(11),3)
             if monomial_weight(sym,wedge) == WEIGHT]
    assert basis
    cols = [{key:1} for key in basis]
    images = [[field_step(col,r,True) for col in cols] for r in range(5)]
    rows = [[block[j].get(key,0) for j in range(len(cols))]
            for block in images for key in set().union(*(set(c) for c in block))]
    rank, kernel = rank_kernel(rows,len(cols))
    # Sym^4 includes a traced Sym^2 copy. The B5 highest kernel has two
    # lines; impose the harmonic trace to isolate the H4 source copy.
    assert len(kernel) == 2 and rank == len(cols)-2
    traces = []
    for vector in kernel:
        traces.append(harmonic_trace({key:c for key,c in zip(basis,primitive(vector)) if c}))
    trace_rows = [[v.get(key,0) for v in traces] for key in set(traces[0]) | set(traces[1])]
    trace_rank, trace_kernel = rank_kernel(trace_rows,2)
    assert trace_rank == 1 and len(trace_kernel) == 1
    mix = primitive(trace_kernel[0])
    full = [sum(mix[j]*primitive(kernel[j])[i] for j in range(2)) for i in range(len(basis))]
    seed = {key:c for key,c in zip(basis,primitive([Fraction(x) for x in full])) if c}
    assert all(not field_step(seed,r,True) for r in range(5))
    assert not harmonic_trace(seed)

    paths = [tuple(x) for x in json.loads((P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json").read_text())["final_paths"]]
    coeff = json.loads((P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json").read_text())["integer_path_coefficients"]
    assert len(paths) == len(coeff) == 21
    columns = []
    for path in paths:
        f = seed
        for r in path: f = field_step(f,r,False)
        columns.append(f)
    field = field_combine(columns,coeff)
    assert field and all(not field_step(field,r,True) for r in range(4))
    assert not fifth(field,field_step)
    physical = ((5,5,5,5),(0,1,2))  # z^4 tensor v1 wedge v2 wedge v3
    coordinate = field.get(physical,0)
    pairing,hits = field_pair(field,physical)
    assert coordinate and pairing
    receipt = {
        "schema":"p06-grade16-q5-20100-field-pairing-v1", "passed":True,
        "regular_E3_domain":"H4(V) tensor Lambda3(V)",
        "highest_weight":list(WEIGHT),
        "highest_weight_space_columns":len(basis),
        "B5_raising_rank":rank,
        "B5_highest_nullity_before_harmonic_trace":2,
        "harmonic_trace_rank_on_highest_kernel":trace_rank,
        "highest_seed":[{"sym":list(key[0]),"wedge":list(key[1]),"coefficient":value} for key,value in sorted(seed.items())],
        "D5_path_count":len(paths),
        "physical_same_weight_coordinate":coordinate,
        "physical_opposite_invariant_pairing":str(pairing),
        "pairing_hits":hits,
        "scope":"Exact abstract field-side nonzero physical longitudinal projection in H4(V) tensor Lambda3(V) for 20100 q5. Target-source Hom scale remains free; C_sigma/Fhat/selector untested.",
    }
    out = P06 / "actual-image-curvature-fourform-grade16-q5-20100-field-pairing.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,hashlib.sha256(out.read_bytes()).hexdigest(),len(basis),rank,coordinate,pairing)


if __name__ == "__main__":
    main()
