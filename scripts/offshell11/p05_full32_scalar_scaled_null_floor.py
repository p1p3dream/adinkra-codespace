#!/usr/bin/env python3
"""Exact lower bound on extra null Euler directions of the scaled scalar form."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

from p05_full32_rest_forward import sha


def verify_panel_ranks(n):
    """Construct coefficient functions isolating each pair column.

    The signs in the Clifford sandwiches, up to one common minus sign,
    are products of z_i with exactly two negative z_i. Work over Q.
    """
    pairs=list(combinations(range(n),2))
    h=n-4
    assert h==12
    for pair in pairs:
        z=[-1 if i in pair else 1 for i in range(n)]
        assert sum(z)==h
        for i,j in pairs:
            # (1-z_i)(1-z_j)/4 is the pair coordinate indicator.
            assert (1-z[i])*(1-z[j])==4*int(pair==(i,j))
            # Even panels: sum of the quadratic signs through i gives h*z_i-1.
            assert sum(z[i]*z[k] for k in range(n) if k!=i)==h*z[i]-1
            # Odd panels: the cubic sum gives h*z_i*z_j-z_i-z_j.
            assert sum(z[i]*z[j]*z[k] for k in range(n) if k not in (i,j))==h*z[i]*z[j]-z[i]-z[j]
    # For linear independence of the sixteen z_i, evaluating a relation on
    # each pair gives sum(c)-2(c_i+c_j)=0. Comparing pairs gives all c_i
    # equal, and n-4 != 0 then kills the common value.
    return [1,n,len(pairs),len(pairs)]


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={k:p05/v for k,v in {
        "trait_degree_bound":"p05_full32_scalar_trait_degree_bound-20261203.json",
        "ordinary_ward":"p05_full32_scalar_ordinary_ward-20261203.json",
        "grade_zero":"p05_full32_scalar_null_initial-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in files.items()}
    depth,ward,zero=(json.loads(p.read_text()) for p in files.values())
    assert depth["exact_ranks"]==verify_panel_ranks(16)
    assert depth["max_theta_degree"]==3 and depth["max_primitive_denominator_s_exponent"]==6
    a,b,c,d=depth["exact_ranks"]
    ranks=[a,b,c-a,d-b]
    dims=[r*256**2 for r in ranks]
    assert dims==depth["theta_layer_dimensions"]
    assert dims[0]==zero["grade_zero_image_dimension"]
    assert sum(dims)==zero["flat_trait_generic_and_special_total"]
    # The active Clifford generator is odd, invertible and degree-preserving.
    assert all(n%2==0 for n in dims)
    shift=-20  # delta^-5 where delta=s^4
    exponent=[[32+shift-2*(r+rr) for rr in range(4)] for r in range(4)]
    assert min(min(row) for row in exponent)==0
    assert [min(row) for row in exponent]==[6,4,2,0]
    null_floor=sum(dims[:3])//2
    rank_ceiling=dims[3]//2
    assert ward["paired_diagonal_orders_in_degree_2_then_3"]==[24,20]
    assert [d+shift for d in ward["paired_diagonal_orders_in_degree_2_then_3"]]==[4,0]
    assert null_floor==4456448 and null_floor-128==4456320
    assert rank_ceiling==3407872
    return {
        "schema":"p05-full32-scalar-scaled-null-floor-v1",
        "scope":"Fixed whole scalar 2x120 saturated trait lattice with delta^-5 Berezin form. No claim of propagating poles or all-momentum regularity.",
        "input_sha256":hashes,
        "independent_rational_panel_ranks":depth["exact_ranks"],
        "theta_layer_dimensions_total":dims,
        "pair_orders_in_s_by_source_and_target_degree":exponent,
        "zero_Euler_row_spaces_per_parity_at_least":null_floor,
        "nonordinary_zero_Euler_row_spaces_per_parity_at_least":null_floor-128,
        "null_kinetic_rank_per_parity_at_most":rank_ceiling,
        "grade_zero_radical_trivial_nonordinary_per_parity":dims[0]//2,
        "grade_zero_pairing_order_in_s_at_least":min(exponent[0]),
        "fixed_lattice_local_gauge_image":"zero: generic K invertible over the fraction field and lattice torsion-free",
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
