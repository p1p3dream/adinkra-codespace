#!/usr/bin/env python3
"""Exact compact rank controls for the parity-sensitive exterior Ward kernel floor."""
from argparse import ArgumentParser
from itertools import combinations
import json
from math import comb
from pathlib import Path

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

from seal_component_euler_action_signature import sha


def symplectic_wedge_floor(pairs):
    # In each coordinate pair, a singly occupied choice blocks wedge by
    # that pair. With m unblocked pairs, wedge adds one full pair with
    # positive sign. Bounds follow from exact rational small matrix ranks.
    data=[]
    total_kernel=0
    max_basis=0
    for m in range(pairs+1):
        multiplicity=comb(pairs,m)*2**(pairs-m)
        ranks=[]
        kernel=0
        for r in range(m+1):
            low=list(combinations(range(m),r))
            up=list(combinations(range(m),r+1))
            tp={s:i for i,s in enumerate(up)}
            entries={}
            for j,s in enumerate(low):
                for a in range(m):
                    if a not in s:
                        i=tp[tuple(sorted((*s,a)))]
                        entries[(i,j)]=QQ.one
            mat=DomainMatrix.from_dok(entries,(len(up),len(low)),QQ)
            rank=mat.rank()
            assert rank==min(len(low),len(up))
            ranks.append(rank)
            kernel+=len(low)-rank
            max_basis=max(max_basis,len(low),len(up))
        data.append({"unblocked_pairs":m,"copies":multiplicity,
                     "incidence_ranks":ranks,"kernel_per_copy":kernel})
        total_kernel+=multiplicity*kernel
    return total_kernel, max_basis, data


def seal(exterior):
    src=json.loads(exterior.read_bytes())
    n=src["exact_null_charge_rank"]
    assert n==16 and src["old_Euler_kernel_mod_gauge_at_nonzero_null"]==[128,128]
    assert src["small_exact_polynomial_sign_controls"]["wrong_projection_detected_cells"]>0
    active_simple=2**(n//2)
    mid=comb(n,n//2)
    r1_even=mid+comb(n,n//2-1)
    r1_odd=2**(n-1)
    r2_or_more=2*mid
    reduced_floor=min(r1_even,r1_odd,r2_or_more)
    assert reduced_floor==r1_even==24310
    algebraic, max_basis, small=symplectic_wedge_floor(n//2)
    assert algebraic==reduced_floor and max_basis==70
    modes=(active_simple//2)*reduced_floor
    assert modes==3111680
    old=src["old_Euler_kernel_mod_gauge_at_nonzero_null"][0]
    extra=modes-old
    generic_simple_each=2**(32//2-1)
    copies=(extra+generic_simple_each-1)//generic_simple_each
    assert extra==3111552 and copies==95 and copies*generic_simple_each==3112960
    return {
        "schema":"11d-exterior-graded-Ward-null-kernel-floor-and-gauge-budget-v1",
        "source_sha256":sha(exterior),
        "active_simple_total_dimension":active_simple,
        "radical_generators":n,
        "reduced_square_residual_kernel_floors":{
            "one_even_entry":r1_even,"one_odd_entry":r1_odd,"two_or_more_entries_per_side":r2_or_more},
        "sharp_single_fibre_graded_intertwiner_floor_each_parity":modes,
        "necessary_new_actual_gauge_directions_at_nonzero_null_each_parity":extra,
        "necessary_full_active_simples_removed_by_new_gauge_generically":copies,
        "necessary_new_actual_gauge_directions_at_generic_nonnull_each_parity":copies*generic_simple_each,
        "symplectic_degree_two_algebraic_control":{
            "exact_kernel":algebraic,"largest_small_matrix_basis_dimension":max_basis,"blocks":small},
        "scope":"keeps the regular exterior Clifford fibres and the inherited old gauge; permits arbitrary extra strict actual gauge and any invariant kinetic. Algebraic sharpness only at one fibre, not physical realization."
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("exterior","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.exterior)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
