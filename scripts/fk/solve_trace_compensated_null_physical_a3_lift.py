#!/usr/bin/env python3
"""Test a fixed-momentum auxiliary-free A3/psi lift of the full physical module."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from solve_trace_compensated_null_joint import clifford
from solve_trace_compensated_null_section import literal_a3, solve, verify
from solve_descendant_reduced_null_module import FIBRES, dot, mul, psi_embedding, terms
from verify_descendant_reduced_null_physical import accum, action
from verify_descendant_prolongation_certificate import sha


def wedges(v, axes=(0,1)):
    out = {}
    for (mask, spin), z in v.items():
        for axis in axes:
            bit = 1<<axis
            if not mask & bit:
                accum(out, (mask|bit, spin), z, (-1)**((mask & (bit-1)).bit_count()))
    return out


def act(v, gamma, wedge):
    out = {}
    for i in range(2):
        real = clifford(gamma, {k:z[i] for k,z in v.items() if z[i]}, wedge)
        for k,x in real.items():
            accum(out,k,(x,0) if not i else (0,x))
    return out


def wtw(v,gamma):
    return act(act(v,gamma,False),gamma,True)


def scale(v,k):
    return {a:(k*r,k*i) for a,(r,i) in v.items() if k}


def project(v,gamma,k):
    for a in (0,9,20):
        if a == k:
            continue
        old = v
        v = wtw(v,gamma)
        for j,z in old.items():
            accum(v,j,z,-a)
        v = scale(v,Q(1,k-a))
    return v


def covariant_derivative(cl, m, a):
    diff = {}
    for d,(j,s) in enumerate(cl["C_inverse_columns"]):
        for mask,z in action(d,m,a).items():
            accum(diff,(mask,j),z,s)
    return diff


def quotient_one(v):
    out = {}
    for (mask,s),z in v.items():
        accum(out,(2 if mask==1 else mask,s),z,-1 if mask==1 else 1)
    return out


def quotient_three(v):
    out = {}
    for mask,z in v.items():
        if mask & 3 == 3:
            continue
        accum(out, mask ^ 3 if mask & 1 else mask, z, -1 if mask & 1 else 1)
    return out


def gravitino(cl, m, a, z):
    gamma = cl["gamma_columns"]
    x = covariant_derivative(cl,m,a)
    for j,v in wedges(z[m]).items():
        accum(x,j,v,-1)
    t2 = act(act(x,gamma,False),gamma,False)
    y = scale(t2,Q(-15,540))
    for j,v in wtw(t2,gamma).items():
        accum(y,j,v,Q(1,540))
    return y


def solve_lift(data,cl,physical,seed):
    labels,form_masks,expr,_=terms(data,cl,physical)
    found_labels,coord=psi_embedding(data,physical)
    assert found_labels == labels == [tuple(x) for x in seed["psi_coordinate_labels"]]
    psi=[{} for _ in range(FIBRES)]
    for m,k,a,b,c,d in seed["exact_solutions"][0]["psi_seeds"]:
        psi[m][k]=(Q(a,b),Q(c,d))
    gamma=cl["gamma_columns"]
    v=[{(1<<(k//32+1),k%32):z for k,row in enumerate(coord) if any(z:=dot(row,pm))}
       for pm in psi]
    A=[{form_masks[i]:z for i,row in enumerate(expr[0]) if any(z:=dot(row,psi[m^1]))}
       for m in range(FIBRES)]

    # Physical psi in the unrescaled descendant is -2 sqrt(i) v. With
    # Z=sqrt(i) z, its required p-wedge is d_cov A - W^2 v/2.
    z_columns = [[],[],[]]
    all_z = [[] for _ in range(6)]
    for m,vm in enumerate(v):
        diff=scale(act(act(vm,gamma,True),gamma,True),Q(-1,2))
        for j,z in covariant_derivative(cl,m,A).items():
            accum(diff,j,z)
        z0={(mask^1,s):z for (mask,s),z in diff.items() if mask & 1}
        assert wedges(z0)==diff
        vm_flip={}
        for (mask,s),z in vm.items():
            j,weight=gamma[0][s]
            accum(vm_flip,(mask,j),z,weight)
        z_columns[0].append(z0)
        z_columns[1].append(wedges(vm))
        z_columns[2].append(wedges(vm_flip))
        for j, vv in ((0,vm),(3,vm_flip)):
            all_z[j].append(wedges(vv,(0,)))
            all_z[j+1].append(wedges(vv,(1,)))
            all_z[j+2].append({k:x for k,x in act(vv,gamma,True).items() if not k[0] & 3})

    # Z^{-1} is 25 P0/28 + 11 P1/8 + P2 on these two-forms.
    # A ignores P2 and i D (sqrt(i) U')/16 contributes -d U'/16.
    sources = []
    for zs in z_columns+all_z:
        source = []
        for z in zs:
            x = project(z,gamma,0)
            y = project(z,gamma,9)
            t = project(z,gamma,20)
            u=scale(x,Q(25,28))
            for j,zz in y.items():
                accum(u,j,zz,Q(11,8))
            reconstructed = scale(u,0)
            for k in (x,y,t):
                for j,zz in k.items():
                    accum(reconstructed,j,zz)
            assert reconstructed==z
            source.append(u)
        sources.append(source)

    M,forms,pairs,delta,_,active=literal_a3(cl,quotient=False)
    terms_by_d={d:[] for d in active}
    for f in forms:
        mask=sum(1<<a for a in f)
        for d in active:
            for j,g in M[f][d].items():
                x,y=pairs[j]
                a=next(a for a in f if a not in (x,y))
                terms_by_d[d].append((mask,((1<<x)|(1<<y),d^delta[a]),Q(-g,16)))
    outputs = []
    for u in sources:
        fock=[]
        for m in range(FIBRES):
            values={}
            for d in active:
                du=action(d,m,u)
                if not du:
                    continue
                for mask,k,c in terms_by_d[d]:
                    if k in du:
                        accum(values,mask,du[k],c)
            fock.append(values)
        outputs.append(fock)

    rows=[]
    all_masks=[sum(1<<a for a in f) for f in combinations(range(11),3)]
    for m in range(FIBRES):
        for mask in all_masks:
            for i in range(2):
                vec=[o[m].get(mask,(0,0))[i] for o in outputs[:3]]
                expected=A[m].get(mask,(0,0))[i]
                rhs=expected-vec[0]
                row={j:v for j,v in enumerate(vec[1:]) if v}
                for j,o in enumerate(outputs[1:3],2):
                    y=o[m].get(mask,(0,0))[1-i]
                    if y:
                        row[j]=y if i else -y
                if row or rhs:
                    rows.append(([m,mask,i],row,rhs))
    result,witness=solve(rows)
    verify(rows,result,witness)
    auxiliary_free_checked=0
    if result is not None:
        z_exact = []
        a_exact = []
        for m in range(FIBRES):
            z = dict(z_columns[0][m])
            a = dict(outputs[0][m])
            for j,z_branch in enumerate(z_columns[1:]):
                c=(result.get(j,0),result.get(j+2,0))
                for k,x in z_branch[m].items():
                    accum(z,k,mul(c,x))
                for k,x in outputs[j+1][m].items():
                    accum(a,k,mul(c,x))
            z_exact.append(z)
            a_exact.append(a)
        assert a_exact == A
        for m,vm in enumerate(v):
            assert gravitino(cl,m,A,z_exact)==scale(vm,-2)
            delta = covariant_derivative(cl,m,A)
            for k,x in wedges(z_exact[m]).items():
                accum(delta,k,x,-1)
            assert delta == scale(act(act(vm,gamma,True),gamma,True),Q(1,2))
            auxiliary_free_checked+=1
    result1 = {
        "ansatz":"Z'=iota_0(d_cov A-W^2 v/2)+p wedge (a v + b Gamma^0 v)",
        "literal_threeform_matches":result is not None,
        "raw_equations":FIBRES*len(all_masks)*2,
        "nonzero_equations":len(rows),
        "a_b_Gaussian_rational":[[str(result.get(i,0)),str(result.get(i+2,0))]
                                 for i in range(2)] if result is not None else None,
        "literal_psi_and_pure_W2_descendant_fibres":auxiliary_free_checked,
        "obstruction":[[i,rows[i][0],str(v)] for i,v in sorted((witness or {}).items())],
        "scope":"In the positive case the full split has no primitive output. In the negative case the test excludes only this algebraic connection ansatz.",
    }
    def system():
        a = [[quotient_three(z) for z in out] for out in outputs[3:]]
        rarita = [[quotient_one(gravitino(cl,m,out,z)) for m in range(FIBRES)]
                  for out,z in zip(outputs[3:],all_z)]
        for kind,expected,actual in (("A3",A,a),("psi",[scale(pm,-2) for pm in v],rarita)):
            for m,q in enumerate(expected):
                targets = set(q).union(*(out[m] for out in actual))
                for k in sorted(targets):
                    for i in range(2):
                        col = [out[m].get(k,(0,0))[i] for out in actual]
                        col += [(1 if i else -1)*out[m].get(k,(0,0))[1-i] for out in actual]
                        rhs = q.get(k,(0,0))[i]
                        if any(col) or rhs:
                            yield ([kind,m,k,i],{j:c for j,c in enumerate(col) if c},rhs)
    rows = list(system())
    answer,obs = solve(rows)
    verify(rows,answer,obs)
    result1["coupled_projection"] = {
        "fit":answer is not None,
        "nonzero_rows":len(rows),
        "basis":["e0 wedge v","e1 wedge v","W9 v",
                 "e0 wedge Gamma0 v","e1 wedge Gamma0 v","W9 Gamma0 v"],
        "coefficients_Gaussian_rational":[[str(answer.get(j,0)),str(answer.get(j+6,0))]
                                          for j in range(6)] if answer is not None else None,
        "obstruction":[[i,rows[i][0],str(c),str(rows[i][2]),
                        [[j,str(x)] for j,x in sorted(rows[i][1].items())]]
                       for i,c in sorted((obs or {}).items())],
        "scope":"Standalone 1760 source block. The equation retains the literal DA term before projecting the Rarita output.",
    }
    return result1


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","seed","output"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    files=[a.descendant,a.clifford,a.physical,a.seed]
    data,cl,physical,seed=(json.loads(p.read_bytes()) for p in files)
    assert seed["input_sha256"]=={p.name:sha(p) for p in files[:3]}
    out=solve_lift(data,cl,physical,seed)
    out.update(schema="11d-trace-compensated-reduced-null-physical-A3-lift-v1",
               input_sha256={p.name:sha(p) for p in files})
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
