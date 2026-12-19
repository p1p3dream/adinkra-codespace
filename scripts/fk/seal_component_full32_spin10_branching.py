#!/usr/bin/env python3
"""Exact D5 old-type screen and weight inputs for the low-multiplicity Gram obstruction."""
from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,sha

# Coordinates are twice the conventional D5 weights in the orthonormal e_i basis.
ZERO = (0,)*5
RHO = (8,6,4,2,0)
FUND = ((2,0,0,0,0),(2,2,0,0,0),(2,2,2,0,0),(1,1,1,1,-1),(1,1,1,1,1))
TARGET = {
    "scalar":ZERO,"metric54":(4,0,0,0,0),"three_form120":(2,2,2,0,0),
    "trace16_plus":(1,1,1,1,1),"trace16_minus":(1,1,1,1,-1),
    "traceless144_plus":(3,1,1,1,1),"traceless144_minus":(3,1,1,1,-1),
}


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def convolve(a,b):
    out=Counter()
    for w,m in a.items():
        for v,n in b.items():
            out[add(w,v)]+=m*n
    return out


def weight_sum(weights):
    return tuple(sum(w[i] for w in weights) for i in range(5))


def dim(a):
    highest=tuple(sum(a[j]*FUND[j][i] for j in range(5)) for i in range(5))
    shifted=add(RHO,highest)
    formula=Fraction(1)
    for i,j in combinations(range(5),2):
        formula*=Fraction((shifted[i]-shifted[j])*(shifted[i]+shifted[j]),
                          (RHO[i]-RHO[j])*(RHO[i]+RHO[j]))
    assert formula.denominator==1
    return int(formula)


def dimensions_through(limit):
    q=deque([ZERO])
    seen={ZERO}
    results=[]
    while q:
        a=q.popleft()
        d=dim(a)
        if d>limit:
            # Every positive root Weyl factor is weakly increasing in the
            # Dynkin labels, so this branch cannot have a smaller descendant.
            continue
        results.append({"dynkin_labels":a,"complex_dimension":d})
        for i in range(5):
            child=tuple(x+int(i==j) for j,x in enumerate(a))
            if child not in seen:
                seen.add(child)
                q.append(child)
    return results


def branching():
    signs=list(product((-1,1),repeat=5))
    spin_plus=[s for s in signs if prod(s)==1]
    spin_minus=[s for s in signs if prod(s)==-1]
    ws=[Counter(),Counter()]
    by_degree=[]
    for degree in range(17):
        weights=Counter(weight_sum(w) for w in combinations(spin_plus,degree))
        ws[degree%2].update(weights)
        by_degree.append(weights)
    assert tuple(sum(w.values()) for w in ws)==(32768,32768)
    weyl=[]
    for perm in permutations(range(5)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        for eps in spin_plus:
            weyl.append((tuple(RHO[i]-eps[i]*RHO[perm[i]] for i in range(5)),sign))
    assert len(weyl)==1920 and len({w for w,_ in weyl})==1920

    def mult(char,highest):
        return sum(s*char[add(highest,w)] for w,s in weyl)

    vector=[tuple(2*s if k==j else 0 for k in range(5)) for j in range(5) for s in (-1,1)]
    sym=Counter(weight_sum(w) for w in combinations_with_replacement(vector,2))
    assert (mult(sym,ZERO),mult(sym,TARGET["metric54"]))==(1,1)
    for spin,src in ((spin_plus,"plus"),(spin_minus,"minus")):
        opp="minus" if src=="plus" else "plus"
        c=convolve(Counter(vector),Counter(spin))
        assert (mult(c,TARGET[f"trace16_{opp}"]),mult(c,TARGET[f"traceless144_{src}"]))==(1,1)
        assert sum(c.values())==160

    metric54=sym.copy()
    metric54[ZERO]-=1
    chars={
        "scalar1":Counter({ZERO:1}),
        "vector10":Counter(vector),
        "half_spin_plus16":Counter(spin_plus),
        "half_spin_minus16":Counter(spin_minus),
        "adjoint45":Counter(weight_sum(w) for w in combinations(vector,2)),
        "metric54":metric54,
        "scalar_plus_metric55":sym,
        "scalar_vector_metric65":sym+Counter(vector),
    }
    rows={}
    for name,char in chars.items():
        c=[convolve(w,char) for w in ws]
        rows[name]={k:[mult(parity,lam) for parity in c] for k,lam in TARGET.items()}
        assert all(i>=0 for v in rows[name].values() for i in v)
    assert rows["scalar1"]=={
        "scalar":[2,0],"metric54":[0,0],"three_form120":[2,0],
        "trace16_plus":[0,1],"trace16_minus":[0,1],
        "traceless144_plus":[0,0],"traceless144_minus":[0,0],
    }
    for name in ("scalar1","vector10","half_spin_plus16","half_spin_minus16","adjoint45"):
        assert rows[name]["metric54"]==[0,0]
    for name in ("vector10","metric54"):
        assert rows[name]["scalar"]==[0,0]
    assert [rows["scalar_plus_metric55"][k][int(i>=3)] for i,k in enumerate(TARGET)]==[2,5,6,1,1,4,4]
    candidates=dimensions_through(65)
    assert sorted(x["complex_dimension"] for x in candidates)==[1,10,16,16,45,54]
    controls={}
    for name in ("scalar","three_form120","trace16_plus","trace16_minus"):
        controls[name]=[[j,mult(c,TARGET[name])] for j,c in enumerate(by_degree)
                        if mult(c,TARGET[name])]
    assert controls=={
        "scalar":[[0,1],[16,1]],"three_form120":[[2,1],[14,1]],
        "trace16_plus":[[1,1]],"trace16_minus":[[15,1]],
    }
    # Each real oscillator direction pair contributes twice the contraction
    # (degree 2 to 1) or creation (degree 14 to 15) squared norm.
    for degree in (2,14):
        for mask0 in (sum(1<<j for j in c) for c in combinations(range(16),degree)):
            transitions=mask0.bit_count() if degree==2 else 16-mask0.bit_count()
            assert 2*transitions==4

    # Creation by the first-positive weights and annihilation of the duals
    # of the first-negative weights are the 16 isotropic charge operators.
    # Their common annihilator is one exterior occupation mask.
    mask=sum(1<<i for i,w in enumerate(spin_plus) if w[0]==1)
    literal=[s for s in range(1<<16) if (s&mask)==mask and (s&~mask)==0]
    assert literal==[mask] and mask.bit_count()==8
    kernel_weight=weight_sum([w for i,w in enumerate(spin_plus) if (mask>>i)&1])
    assert kernel_weight==(8,0,0,0,0)
    maxfirst=max(w[0] for w in ws[0]|ws[1])
    assert maxfirst==8
    residual=tuple(x-y for x,y in zip(TARGET["metric54"],kernel_weight))
    assert residual==(-4,0,0,0,0) and (residual[0]-residual[1])//2==-2
    return {
        "D5_Weyl_terms":len(weyl),"minimal_carrier_even_odd":[32768,32768],
        "old_type_multiplicities_unreversed_even_odd":rows,
        "all_irreducible_complex_types_through_dimension_65":candidates,
        "minimum_real_multiplicity_for_old_type_occurrence":55,
        "lower_bound_real_multiplicity_for_uniform_orthogonal_Gram":65,
        "scalar_multiplicity_Fock_degrees":controls,
        "forbidden_charge_joint_kernel":{
            "charge_dimension":16,"Fock_kernel_dimension":1,"exterior_degree":8,
            "twice_kernel_weight":kernel_weight,"max_Fock_twice_e1":maxfirst,
            "required_twice_multiplicity_weight":residual,"alpha1_coroot_weight":-2},
    }


def old_control(root,witt,line):
    w=json.loads(witt.read_bytes())
    l=json.loads(line.read_bytes())
    assert l["source_sha256"]["witt"]==sha(witt)
    labels=w["source_sha256"]
    manifest=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    spec=manifest["formats"]["H1760MJ1"]
    ep=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    qp=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    gp=root/spec["path"]
    assert sha(ep)==labels["Euler"] and sha(qp)==labels["six_FB_and_BF"] and sha(gp)==spec["sha256"]
    eo,_=header(ep,b"EQSUSYP1","<6IQ4i")
    qo,_=header(qp,b"QGAUGEP1","<4IQ")
    ga=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=D*S*S)
    gamma=ga.reshape(D,S,S).astype(np.int64)
    ke=np.memmap(ep,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    ef=np.memmap(ep,dtype="<i2",mode="r",offset=eo+ke.nbytes,shape=(D,F,F))[0,S:,S:].astype(np.int64)
    f6=np.memmap(qp,dtype="<i4",mode="r",offset=qo+4*S*B*F,shape=(D,S,F,B))[0]
    full=list(combinations_with_replacement(range(D),2))+list(combinations(range(D),3))
    keep=[j for j,axes in enumerate(full) if 0 not in axes]
    kb4=-ke[0][np.ix_(keep,keep)].astype(np.int64)
    kb4[55:]*=2
    fq=f6[:,S:,:][:,:,keep].astype(np.int64)
    trace=np.array([int(len(full[j])==2 and full[j][0]==full[j][1]) for j in keep])
    y=gamma[1:].reshape(320,S)
    assert np.array_equal(kb4@trace,-9*trace)
    assert np.array_equal(y.T@y,10*np.eye(S,dtype=np.int64))
    assert np.array_equal(ef@y,-9*y)
    assert w["old_bosonic_quotient"]["kinetic_inertia"]==[174,1,0]
    assert w["old_fermionic_quotient"]["kinetic_inertia"]==[288,32,0]
    # The authenticated all-pair boson closure includes the norm relation
    # B_x F_x=||x||² in the actual timelike quotient.
    assert w["exact_integer_products"]["boson_closure_cells"]==len(PAIRS)*175**2

    f_scalar=fq@trace
    assert not (10*f_scalar-(f_scalar@y)@y.T).any()
    f_trace=y.T@fq[:,:,:55]
    diag=np.flatnonzero(trace)
    off=np.flatnonzero(trace[:55]==0)
    assert len(diag)==10 and len(off)==45
    assert not f_trace[:,:,off].any()
    assert not (f_trace[:,:,diag[1:]]-f_trace[:,:,diag[0],None]).any()
    trace_tensor=y.T@fq[:,:,55:]
    three_trace=int(np.count_nonzero(trace_tensor))
    assert three_trace==3840
    trace_mat=trace_tensor.reshape(S*S,120)
    assert np.array_equal(trace_mat.T@trace_mat,32*np.eye(120,dtype=np.int64))
    assert np.array_equal(kb4[55:,55:],2*np.eye(120,dtype=np.int64))
    return {
        "input_sha256":{"line_witness":sha(line),"witt":sha(witt),"gamma":spec["sha256"],
                        "Euler":labels["Euler"],"BF_FB6":labels["six_FB_and_BF"]},
        "old_trace_scalar_eigenvalue_KB_times_4":-9,
        "old_trace_spinor_eigenvalue_E":-9,
        "old_scalar_to_gamma_traceless_checked_cells":int(f_scalar.size),
        "old_traceless_metric_to_gamma_trace_checked_cells":S*S*54,
        "old_three_form_to_gamma_trace_nonzero_cells":three_trace,
        "old_three_form_full_trace_Gram_cells":120**2,
        "old_three_form_sum_negative_trace_norm":"4/5",
        "W65_negative_scalar_and_vector_branch_three_form_pullback":{
            "W1_signed_Gram_multiplier":"-1/5",
            "W54_signed_Gram_multiplier":"7/10",
            "scope":"necessary under same old cross arrows and orthogonal uniform-kinetic compression"},
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","witt","line","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z={"schema":"11d-full32-Spin10-branching-and-uniform-Gram-screen-v1",
       **branching(),**old_control(a.root,a.witt,a.line),
       "scope":"type occurrence and a uniform invariant orthogonal-Gram lower bound; no Lorentz or polynomial lift claim"}
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["minimum_real_multiplicity_for_old_type_occurrence"],
          z["lower_bound_real_multiplicity_for_uniform_orthogonal_Gram"],
          z["forbidden_charge_joint_kernel"],flush=True)
