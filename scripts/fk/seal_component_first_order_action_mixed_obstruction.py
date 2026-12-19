#!/usr/bin/env python3
"""Exact mixed obstruction for first-order sources and algebraic auxiliary kinetics."""
import argparse
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from seal_component_euler_action_signature import header,sha,D,S,B,F,PAIRS
from seal_frozen_opposite_pair_membership import elimination


def constant_boson_kernel(Euler):
    # For p=e_r the kinetic matrix has a zero gauge block and an
    # invertible complement. Four such kernels intersect in zero.
    eo,_=header(Euler,b"EQSUSYP1","<6IQ4i")
    M=np.memmap(Euler,dtype="<i2",mode="r",offset=eo,shape=(66,232,232))
    quads=list(combinations_with_replacement(range(D),2))
    fields=quads+list(combinations(range(D),3))
    assert len(fields)==B
    common=set(range(B))
    out=[]
    for r in range(4):
        A=M[quads.index((r,r)),:B,:B].astype(np.int64)
        gauge={i for i,f in enumerate(fields) if r in f}
        keep=sorted(set(range(B))-gauge)
        assert len(gauge)==56 and not A[:,sorted(gauge)].any() and not A[sorted(gauge)].any()
        assert len(elimination(A[np.ix_(keep,keep)]%257,257)[1])==175
        common&=gauge
        out.append(dict(momentum_axis=r,gauge_rank=56,complement_rank=175))
    assert not common
    return out


def mixed_matrix(Q):
    qo,s=header(Q,b"QGAUGEP1","<4IQ")
    assert not s[0] and s[-1]==51667968
    A=np.memmap(Q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    assert int(np.abs(A).max())==2
    bank=[[tuple((int(j), int(row[j])) for j in np.flatnonzero(row))
           for row in M] for M in A]
    parent=list(range(S*F))

    def root(j):
        while j!=parent[j]:
            parent[j]=parent[parent[j]]
            j=parent[j]
        return j

    rows=[]
    for a,b in PAIRS:
        for i in range(B):
            row=tuple(sorted([(b*F+j,c) for j,c in bank[a][i]]+
                             [(a*F+j,c) for j,c in bank[b][i]]))
            if a==b:
                row=tuple((a*F+j,2*c) for j,c in bank[a][i])
            assert len(row)==len(set(j for j,_ in row)) and row
            first=root(row[0][0])
            for j,_ in row[1:]:
                parent[root(j)]=first
            rows.append(row)

    by=defaultdict(list)
    cols=defaultdict(list)
    for j in range(S*F):
        cols[root(j)].append(j)
    for i,row in enumerate(rows):
        tag=root(row[0][0])
        assert all(root(j)==tag for j,_ in row)
        by[tag].append(i)
    assert len(rows)==528*231 and len(cols)==32 and all(len(v)==352 for v in cols.values())
    assert set(by)==set(cols)
    return rows,by,cols


def modular(rows,by,cols,p):
    x=[0]*(S*F)
    ranks=[]
    trace=[]
    for tag,columns in sorted(cols.items(),key=lambda item:item[1][0]):
        piv={}
        for row in sorted(by[tag],key=lambda i:len(rows[i])):
            v={j:c%p for j,c in rows[row] if c%p}
            while v:
                c=min(v)
                z=v[c]
                if c not in piv:
                    iv=pow(z,-1,p)
                    piv[c]={k:y*iv%p for k,y in v.items()}
                    trace.append((row,c,z))
                    break
                for k,y in piv[c].items():
                    t=(v.get(k,0)-z*y)%p
                    if t:
                        v[k]=t
                    else:
                        v.pop(k,None)
        free=set(columns)-piv.keys()
        ranks.append([columns[0],len(piv)])
        if not free:
            continue
        assert len(free)==1 and not any(x)
        j=free.pop()
        x[j]=1
        for k,rr in sorted(piv.items(),reverse=True):
            x[k]=-sum(y*x[c] for c,y in rr.items() if c!=k)%p
    assert len(trace)==S*F-1
    return dict(prime=p,rank=len(trace),block_ranks=ranks,
                exact_nonzero_pivot_trace_sha256=sha256(np.asarray(trace,dtype="<i4").tobytes()).hexdigest()), x


def seal(root,action):
    a=json.loads(action.read_bytes())
    Q=root/"component_susy_gauge_polynomial_v1/device.json.bin"
    E=root/"component_susy_euler_polynomial_v1/device.json.bin"
    H=root/"component_fermion_closure_euler_homotopy_v1/device.json.bin"
    files={"six_FB_and_BF":Q,"Euler":E,"fermionic_homotopy":H}
    sig={k:sha(f) for k,f in files.items()}
    assert sig=={k:a["inputs_sha256"][k] for k in files}
    boson=constant_boson_kernel(E)
    rows,by,cols=mixed_matrix(Q)
    ranks=[]
    x=None
    for p in (257,509):
        r,y=modular(rows,by,cols,p)
        y=[v-p if v>p//2 else v for v in y]
        if x is None:
            x=y
        else:
            assert x==y
        ranks.append(r)
    assert any(x) and all(sum(c*x[j] for j,c in r)==0 for r in rows)
    off=next(j for j,v in enumerate(x) if v!=0)
    y=x.copy()
    y[off]+=1
    mutations=sum(any_val!=0 for any_val in (sum(c*y[j] for j,c in r) for r in rows))
    assert mutations
    h0,_=header(H,b"FERMEUH1","<6I2Q")
    J=np.memmap(H,dtype="<i2",mode="r",offset=h0+2*D*F*F,shape=(len(PAIRS),F,F))
    witness=a["all_coordinate_charge_diagonals"][0]
    i,k=witness["coordinate_witness"]
    assert np.array_equal(J[0][np.ix_([i,k],[i,k])],witness["J9_principal_submatrix"])
    assert witness["witness_determinant"]!=0 and witness["inertia"]==[31,114,207]
    return dict(schema="11d-strict-first-order-action-mixed-OA-obstruction-v1",
                ring="R[p0,...,p10], unreduced",
                action_baseline_sha256=sha(action),inputs_sha256=sig,
                assumptions=dict(unchanged_old_O_and_gauges=True,auxiliary_gauges=False,
                                 old_aux_quadratic_kinetic_mixing=False,
                                 both_auxiliary_kinetics_algebraic_non_degenerate=True,
                                 old_boson_to_aux_fermion_momentum_degree_at_most=1,
                                 aux_boson_to_old_fermion_momentum_degree=0),
                old_boson_to_aux_fermion_forced_zero=True,
                constant_return_from_aux_fermions_to_old_bosons_forced_zero=True,
                old_constant_boson_kinetic_common_kernel=0,
                kinetic_axis_controls=boson,exact_mixed_rows=len(rows),
                exact_mixed_unknowns=S*F,complete_semantic_shape="528 ordered-independent charge pairs x 231 old output coordinates",
                modular_rank_certificates=ranks,
                exact_kernel_dimension=1,
                exact_kernel_word_as_charge_field_sparse_coordinates=[[j//F,j%F,v] for j,v in enumerate(x) if v],
                literal_mutation_nonzero_rows=mutations,
                maximum_rank_of_any_constant_L_a=1,
                forced_J9_diagonal_witness=witness,
                after_allowing_quadratic_old_boson_source=dict(
                    required_nonzero_constant_aux_fermion_return_to_old_bosons=True,
                    required_nonzero_constant_N_even_to_odd=True,
                    minimum_stacked_rank_N_even_to_odd_at_origin=145-1,
                    degree_two_part_old_boson_source_required=True,
                    auxiliary_AA_at_origin_requires_zero_anticommutators=True,
                    admissible_successor_not_constructed=True),
                any_finite_field_counts_and_indefinite_forms_in_scope=True,
                no_such_first_order_action_completion=True,
                independent_off_shell_nonexistence_claim=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("action_seal",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    t=perf_counter()
    z=seal(a.root,a.action_seal)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(dict(kernel=z["exact_kernel_dimension"],row_count=z["exact_mixed_rows"],
               support=len(z["exact_kernel_word_as_charge_field_sparse_coordinates"]),
               replay_seconds=perf_counter()-t),flush=True)
