#!/usr/bin/env python3
"""Certify one source with metric, A3, psi and zero primitive potentials."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from solve_descendant_reduced_null_module import FIBRES, derivative, dot, mul, terms
from solve_trace_compensated_null_physical_a3_lift import (
    act, covariant_derivative, gravitino, project, quotient_one, quotient_three, scale, wedges,
)
from verify_descendant_prolongation_certificate import sha
from verify_descendant_reduced_null_physical import accum
from verify_typed_metric_reduced_null_physical_lift import check as metric_check, metric_source


def A_U(cl, source):
    """Apply the literal A potential, after removing the compensator band."""
    gamma=cl["gamma_columns"]
    out=[{} for _ in range(FIBRES)]
    checks=0
    for n,u in enumerate(source):
        mix=dict(u)
        for j,z in project(u,gamma,20).items():
            accum(mix,j,z,-1)
        for (mask,s),z in mix.items():
            for a in range(11):
                if mask>>a & 1:
                    continue
                d,c=gamma[a][s]
                if d>=16:
                    continue
                m=n^(1<<(d//2))
                index,phase=derivative(d,m)
                assert index==n
                sign=(-1)**((mask & ((1<<a)-1)).bit_count())
                # The emitter is -i times the Clifford coefficient /16.
                # D_raw U_raw = i d U in these normalized fibre coordinates.
                accum(out[m],mask | (1<<a),mul(phase,z),Q(c*sign*(-1 if not a else 1),16))
                checks+=1
    return out,checks


def pack(rows):
    return [[m,k if isinstance(k,int) else list(k),r.numerator,r.denominator,i.numerator,i.denominator]
            for m,fibre in enumerate(rows) for k,(r,i) in sorted(fibre.items())]


def U_from_Z(z,gamma):
    u={}
    for band,c in ((0,Q(25,28)),(9,Q(11,8)),(20,Q(1))):
        for k,x in project(z,gamma,band).items():
            accum(u,k,x,c)
    return u


def literal_aux_zero_obstruction(cl,v,A,flipped):
    gamma=cl["gamma_columns"]
    # If both primitive potentials vanish and psi_raw=-2 sqrt(i) v,
    # Z differs from this particular solution by p wedge Y.
    z0=[]
    for m,vm in enumerate(v):
        target=covariant_derivative(cl,m,A)
        for k,z in act(act(vm,gamma,True),gamma,True).items():
            accum(target,k,z,Q(-1,2))
        z={(mask^1,s):x for (mask,s),x in target.items() if mask & 1}
        assert wedges(z)==target
        z0.append(z)
    branches=[z0,[wedges(vm) for vm in v],[wedges(vm) for vm in flipped]]
    outputs=[A_U(cl,[U_from_Z(z,gamma) for z in branch])[0] for branch in branches]
    m,k=3,84
    q=[[str(x) for x in a[m].get(k,(0,0))] for a in outputs]
    desired=[str(x) for x in A[m][k]]
    assert q[1:]==[["0","0"],["0","0"]] and q[0]!=desired
    return {
        "Fock_state":m,"A3_axis_mask":k,"desired":desired,"baseline":q[0],
        "responses_to_p_wedge_v_and_p_wedge_Gamma0_v":q[1:],
        "all_H_Spin9_choices_have_zero_typed_A3":True,
        "scope":"This one row excludes both primitive potentials zero for the fixed extraction on the reduced physical module, after Spin9 averaging.",
    }


def certify(data, cl, physical, seed, metric, induced, null_replay):
    assert null_replay["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    assert induced["schema"]=="11d-typed-H-induced-null-A3-v1" and not induced["values"]
    assert induced["independent_ordered_word_replay"]
    assert induced["component_real_imag_rows"]==84480 and induced["gamma_traceless_input_mutation_nonzero"]>0
    assert induced["strict_A3_combination"]==[1,0,0,1,81776]
    metric_result=metric_check(data,cl,physical,seed,metric)
    psi,coord,H=metric_source(data,cl,physical,seed)
    _,form_masks,expr,_=terms(data,cl,physical)
    gamma=cl["gamma_columns"]
    A=[{form_masks[i]:z for i,row in enumerate(expr[0]) if any(z:=dot(row,psi[m^1]))}
       for m in range(FIBRES)]
    v=[{(1<<(k//32+1),k%32):z for k,row in enumerate(coord) if any(z:=dot(row,pm))}
       for pm in psi]
    U,Z,flipped=[],[],[]
    for m,vm in enumerate(v):
        flip={}
        for (mask,s),x in vm.items():
            d,c=gamma[0][s]
            accum(flip,(mask,d),x,c)
        flipped.append(flip)
        z=scale(wedges(vm,(0,)),Q(-673,29))
        for (mask,s),x in act(flip,gamma,True).items():
            if not mask & 3:
                accum(z,(mask,s),x,Q(17,29))
        u=U_from_Z(z,gamma)
        # Replay the emitted forward connection, not only its inverse.
        forward={}
        for band,c in ((0,Q(28,25)),(9,Q(8,11)),(20,Q(1))):
            for k,x in project(u,gamma,band).items():
                accum(forward,k,x,c)
        assert forward==z
        U.append(u)
        Z.append(forward)
    emitted,checks=A_U(cl,U)
    assert [quotient_three(x) for x in emitted]==A
    R=[]
    primitive=0
    for m,vm in enumerate(v):
        r=gravitino(cl,m,emitted,Z)
        R.append(r)
        assert quotient_one(r)==scale(vm,-2)
        aux=covariant_derivative(cl,m,emitted)
        for k,x in wedges(Z[m]).items():
            accum(aux,k,x,-1)
        for k,x in act(act(r,gamma,True),gamma,True).items():
            accum(aux,k,x,Q(1,4))
        assert not wedges(aux)
        primitive+=len(aux)
    inputs={"H_normalized":pack(H),"U_normalized":pack(U),"scale":0}
    result={
        "same_source_all_three_fields_mod_gauge":True,"closed_primitive_correction_zero":True,
        "both_primitive_potentials_zero":primitive==0,"combined_primitive_potential_nonzero_entries":primitive,
        "literal_A3_and_Rarita":emitted==A and R==[scale(vm,-2) for vm in v],
        "physical_ranks_h_A_psi_and_joint_boson":[44,84,128,128],
        "metric_cells":metric_result["metric_equations_verified_over_Qi"],
        "typed_H_A3_real_imag_cells":induced["component_real_imag_rows"],
        "A_U_raw_active_contributions":checks,"A_U_component_cells":165*FIBRES,
        "connection_and_Rarita_gauge_quotient_fibres":FIBRES,
        "source_normalization":"H_raw=H_normalized/sqrt(i); U_raw=sqrt(i)*U_normalized; scale=0",
        "target_normalization":"A=A_raw; psi_raw=-2 sqrt(i) v",
        "scope":"One combined source at nonzero reference null momentum, with radical derivatives set to zero. No claim for generic momentum, arbitrary radical action, or the frozen source.",
    }
    if induced.get("other_Spin9_metric_A3_nonzero_entries")==0:
        result["both_primitive_potentials_zero_obstruction"]=literal_aux_zero_obstruction(cl,v,A,flipped)
    return inputs,result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","seed","metric","induced","null_replay","output","source"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    files=[a.descendant,a.clifford,a.physical,a.seed,a.metric,a.induced,a.null_replay]
    data,cl,physical,seed,metric,induced,null_replay=(json.loads(f.read_bytes()) for f in files)
    hashes={f.name:sha(f) for f in files}
    assert seed["input_sha256"]=={f.name:hashes[f.name] for f in files[:3]}
    for f in files[:4]:
        assert induced["input_sha256"][f.name]==hashes[f.name]==null_replay["sha256"][f.name]
    if "metric_fixture_sha256" in induced:
        assert induced["metric_fixture_sha256"]==hashes[a.metric.name]
    source,out=certify(data,cl,physical,seed,metric,induced,null_replay)
    source.update(schema="11d-trace-compensated-combined-reduced-null-source-v1",input_sha256=hashes)
    a.source.write_text(json.dumps(source,separators=(",",":"))+"\n")
    out.update(schema="11d-trace-compensated-combined-reduced-null-lift-verification-v1",
               input_sha256=hashes,source_sha256=sha(a.source),
               nonzero_source_coefficients={k:len(source[k]) for k in ("H_normalized","U_normalized")})
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
