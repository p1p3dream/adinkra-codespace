#!/usr/bin/env python3
"""Compact Spin(9)-center and parity replacement conditions for buried kernels."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, zeros

from seal_component_euler_action_signature import sha


def multilane_control():
    # Four radical labels, three exterior copies. Two SOC lines are
    # chosen across copies rather than along individual coordinate slots.
    n,d,m=4,16,3
    N=d*m
    Q=[]
    for i in range(n):
        A=zeros(N)
        for k in range(m):
            for w in range(d):
                if w&(1<<i):
                    A[k*d+(w^(1<<i)),k*d+w]=(-1)**((w&((1<<i)-1)).bit_count())
        Q.append(A)
    L=zeros(N,2)
    L[0,0]=L[d,0]=L[d,1]=L[2*d,1]=1
    assert L.rank()==2
    socle = N-Matrix.vstack(*Q).rank()
    radical=Matrix.hstack(*Q)
    assert radical.row_join(L).rank()==radical.rank()
    ann=Matrix.vstack(*(x.T for x in L.T.nullspace()))
    pre=Matrix.vstack(*(ann*A for A in Q))
    pre_dim=N-pre.rank()
    even=[k*d+w for k in range(m) for w in range(d) if w.bit_count()%2==0]
    assert len(even)-pre[:,even].rank()==socle
    replacement=pre_dim-socle
    assert (socle,replacement)==(3,8)
    return {
        "radical_generators":n,"number_of_copy_mixed_buried_lines":2,
        "socle_before":socle,"replacement_dimension":replacement,
        "replacement_purely_odd_and_center_negative":True,
        "socle_after":socle-2+replacement,"top_after":N-radical.rank(),
    }


def seal(unburied, cap, wave, torsion):
    u,c,w,t=(json.loads(p.read_bytes()) for p in (unburied,cap,wave,torsion))
    n=u["null_radical_dimension"]
    assert n==16 and u["null_radical_spin9_even_clifford_basis_rank"]==n*n
    assert u["replacement_dimensions_for_Spin9_invariant_lines"]==[0,n]
    assert w["null_socle_top_reduced"]=={"plus":[2,16],"minus":[1,1]}
    assert w["line_quotient_socle_top_reduced"]=={"plus":[1,16],"minus":[16,1]}
    assert t["null_line_parity"]=="even before restoring the active Clifford factor"
    return {
        "schema":"11d-null-buried-kernel-graded-Spin9-center-selection-v1",
        "source_sha256":{k:sha(p) for k,p in (("unburied",unburied),("double_cap",cap),
                        ("one_sided",wave),("buried_torsion",torsion))},
        "replacement_parity_and_center_relative_to_physical_label":[-1,-1],
        "balanced_total_dimension_positive_ordinary_simple_count_multiple":n,
        "balanced_each_parity_dimension_positive_mixed_simple_count_lower_bound":2*n,
        "balanced_graded_plus_center_forbids_center_pure_buried_kernel":True,
        "ordinary_single_line_required_defects":[
            {"physical_parity":"even","center_positive_even_trivial":1,
             "center_negative_odd_spinor_copies":[0,-1],"all_other_labels":0},
            {"physical_parity":"odd","center_positive_odd_trivial":1,
             "center_negative_even_spinor_copies":[0,-1],"all_other_labels":0}],
        "one_sided_exact_defect_in_three_nonzero_coefficient_labels":{
            "plus":[1,0],"minus":[1,-1],"labels":["even_trivial","odd_spinor16"]},
        "compact_mixed_multiple_line_control":multilane_control(),
        "scope":"paired null radical modules with buried semisimple physical kernels; graded compact defects relative to opposite Ward top, not arbitrary unbalanced gauges or physical-action construction"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("unburied","cap","wave","torsion","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.unburied,a.cap,a.wave,a.torsion)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
