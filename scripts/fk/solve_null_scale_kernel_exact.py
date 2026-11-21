#!/usr/bin/env python3
"""Lift the scale kernel to characteristic zero and solve its literal Rarita restriction."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from certify_null_scale_matter_kernel import acted
from reconstruct_physical_x5_scalar_candidates import bounded_fraction
from replay_ordinary_null_weyl_dependencies import sha


def obj(p):
    return json.loads(p.read_text())


def accumulate(rows,k,z):
    a,b=rows.get(k,(Q(0),Q(0)))
    u,v=z
    x=a+u,b+v
    if any(x):rows[k]=x
    else:rows.pop(k,None)


def mul(a,b):
    x,y=a;u,v=b
    return x*u-y*v,x*v+y*u


def div(a,b):
    x,y=b
    n=x*x+y*y
    return mul(a,(x/n,-y/n))


def gaussian_rank(rows):
    e={}
    for key,row in sorted(rows.items()):
        row=row.copy()
        while row:
            j=min(row)
            z=row[j]
            if j not in e:
                e[j]={k:div(w,z) for k,w in row.items()}
                break
            for k,v in e[j].items():accumulate(row,k,mul(v,(-z[0],-z[1])))
    return len(e)


def main():
    a=ArgumentParser(description=__doc__)
    for k in ("hessian","four_form","rarita","out"):a.add_argument(k,type=Path)
    p=a.parse_args()
    h=obj(p.hessian);g=obj(p.four_form);r=obj(p.rarita)
    assert h["input_hashes"]["G4"]==sha(p.four_form) and h["input_hashes"]["Rarita"]==sha(p.rarita)
    assert h["G4_zero_forces_every_pair_of_radical_derivatives_to_kill_scale"]
    m=h["prime"]
    mod=h["verified_transverse_kernel_basis_in_field"]
    assert len(mod)==9 and h["active_matrix_rank"]==4087
    free=set(range(4096))-{i for b in h["blocks"] for i in b["chosen_input_columns"]}
    assert len(free)==9
    basis=[]
    for u in mod:
        v={int(k):tuple(bounded_fraction(c,m) for c in w) for k,w in u.items()}
        assert all(all(x is not None for x in z) for z in v.values())
        f,=set(v)&free
        assert v[f]==(Q(1),Q(0))
        free.remove(f)
        basis.append(v)
    by=defaultdict(list)
    for i,v in enumerate(basis):
        for k,z in sorted(v.items()):
            by[k//256].append((i,k%256,z))
    test={}
    for f,d,r0,a,b,c,e in g["terms"]:
        if f&3:continue
        t=Q(a,b),Q(c,e)
        for i,k,z in by[r0-16]:
            value=acted(d,k)
            if value:
                out,c1=value
                accumulate(test,(f,out,i),mul(t,mul(c1,z)))
    assert not test
    projected=[]
    for i,probe in enumerate(r["probes"]):
        rows={}
        for w,a,b,c,d in probe:
            x=[((w>>j)&63)-1 for j in (12,6,0)]
            j=[u for u,d in enumerate(x) if d>=16]
            assert j
            if len(j)>1:continue # The certified radical Hessian is zero.
            k=j[0]
            radical=x.pop(k)-16
            coef=((-1)**(len(x)-k)*Q(a,b),(-1)**(len(x)-k)*Q(c,d))
            for e,bit,z in by[radical]:
                t=z
                for j in reversed(x):
                    value=acted(j,bit)
                    if value is None:break
                    bit,w0=value
                    t=mul(t,w0)
                else:
                    row=rows.setdefault(bit,{})
                    accumulate(row,e,mul(t,coef))
        if i:
            assert not any(rows.values())
        projected.append(rows)
    rank=gaussian_rank(projected[0])
    out={"schema":"11d-ordinary-null-scale-matter-kernel-characteristic-zero-v1",
         "transverse_matrix_rank_exact":4087,"transverse_first_kernel_dimension_per_active_copy":9,
         "exact_first_kernel_basis":[{k:[str(z[0]),str(z[1])] for k,z in v.items()} for v in basis],
         "radical_Hessian_zero":True,"G4_only_grade_15_dimension_per_active_copy":9,
         "first_Rarita_probe_rank_on_grade_15":rank,
         "G4_and_Rarita_grade_15_dimension_per_active_copy":9-rank,
         "all_256_active_indices_are_free_in_top_radical_grade_per_active_copy":True,
         "full_regular_algebra_G4_kernel_dimension":256*(256+9),
         "full_regular_algebra_G4_and_Rarita_kernel_dimension":256*(256+9-rank),
         "inputs_sha256":{"hessian":sha(p.hessian),"G4":sha(p.four_form),"Rarita":sha(p.rarita)},
         "scope":"Exact fixed-null pure-scale matter kernel. The first prolongation forces radical degree 15 or 16. At 15 the sixteen radical derivatives give every first-kernel tuple independently, and at 16 all scale matter curvatures vanish. Not the metric kernel or a physical gauge construction."}
    with p.out.open("x") as z:json.dump(out,z,indent=2,sort_keys=True);z.write("\n")
    print("Literal Rarita rank on 9 exact G4 grade-15 scale directions:",rank)


if __name__=="__main__":
    main()
