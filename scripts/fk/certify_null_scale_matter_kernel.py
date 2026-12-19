#!/usr/bin/env python3
"""Test whether the ordinary null scale four-form already kills its Rarita response."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
from struct import unpack
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from extend_ordinary_weyl_null_prime_replay import solve
from replay_ordinary_null_weyl_dependencies import P,check_null_chart,sha

SIGNS=(1,-1,1,-1,-1,1,-1,1)


def acted(d,m):
    """Active null algebra on its 256-state spin module."""
    j=d if d<8 else 15-d
    occupied=(m>>j)&1
    if occupied!=(d>=8):return None
    s=(-1)**((m&((1<<j)-1)).bit_count())
    return m^(1<<j),(s,0) if d<8 else (0,2*s*SIGNS[j])


def mod(z,p):
    f=Fraction(*z)
    return f.numerator*pow(f.denominator,-1,p)%p


def main():
    a=ArgumentParser(description=__doc__)
    for k in ("four_form","rarita_scale","tables","out"):a.add_argument(k,type=Path)
    a.add_argument("--prime-index",type=int,choices=range(3),default=0)
    p=a.parse_args()
    g=json.loads(p.four_form.read_text()); q=json.loads(p.rarita_scale.read_text())
    assert g["schema"]=="11d-literal-ordinary-null-scale-entire-G4-rows-v1"
    assert q["schema"]=="11d-literal-strict-Rarita-null-independent-scale-v1"
    assert q.get("chart_B5_p1",0)==0 and g["strict_A3_plan_sha256"]==q["strict_A3_plan_sha256"]
    prime=P[p.prime_index]
    check_null_chart(p.tables)
    tab=unpack("<24576I",p.tables.read_bytes()[12:12+4*24576])
    for a in range(32):
        for b in range(32):
            off=2048+22*(32*a+b)
            bracket=(0,SIGNS[min(a,b)]%P[0]) if a<16 and b==15-a else (0,0)
            assert tab[off:off+2]==bracket
    rows=defaultdict(dict)
    forms=set()
    transverse=set()
    for f,d,r,a,b,c,e in g["terms"]:
        assert f.bit_count()==3
        forms.add(f)
        if f&3:continue
        transverse.add(f)
        assert 0<=d<16<=r<32
        x,y=mod((a,b),prime),mod((c,e),prime)
        for m in range(256):
            z=acted(d,m)
            if z is None:continue
            j,(u,v)=z
            right=256*(r-16)+m
            row=rows[f,j]
            i,k=row.get(right,(0,0))
            t=((i+x*u-y*v)%prime,(k+x*v+y*u)%prime)
            if any(t):row[right]=t
            else:row.pop(right,None)
    assert len(forms)==120 and len(transverse)==84
    rows={key:val for key,val in rows.items() if val}
    heads=list(range(4096))
    def find(j):
        while j!=heads[j]:
            heads[j]=heads[heads[j]]
            j=heads[j]
        return j
    for val in rows.values():
        x,*rest=val
        for y in rest:heads[find(y)]=find(x)
    regions=defaultdict(list)
    for j in range(4096):regions[find(j)].append(j)
    erows=defaultdict(list)
    for k,val in rows.items():erows[find(next(iter(val)))].append((k,val))
    count=0; proofs=[]; kcols=[]
    for h in sorted(regions):
        cols=regions[h]; seq=sorted(erows[h])
        index={j:i for i,j in enumerate(cols)}
        A=np.zeros((len(seq),len(cols),2),dtype=np.int64)
        for i,(_,v) in enumerate(seq):
            for j,x in v.items():A[i,index[j]]=x
        ri,ci,d=rank(A,prime)
        ii,jj,e=rank(A[np.ix_(ri,ci)],prime)
        assert ii==jj==list(range(len(ri))) and e==d and any(d)
        count+=len(ci)
        if len(ci)<len(cols):
            sol=solve(A,prime,ci,ri)
            for j in sorted(set(range(len(cols)))-set(ci)):
                vec={cols[j]:(1,0)}
                for k,i in enumerate(ci):
                    z=tuple(int(-x)%prime for x in sol[k,j])
                    if any(z):vec[cols[i]]=z
                kcols.append(vec)
        proofs.append({"size":len(cols),"rank":len(ci),"rows":len(seq),
                       "chosen_row_coordinates":[seq[i][0] for i in ri],
                       "chosen_input_columns":[cols[i] for i in ci],"determinant":d})
    radical_counts=[]
    for probe in q["probes"]:
        total=0
        for w,*z in probe:
            u=[((w>>k)&63)-1 for k in (0,6,12)]
            assert all(0<=i<32 for i in u) and w>>18==0
            assert any(i>=16 for i in u)
            total+=1
        radical_counts.append(total)
    U=defaultdict(dict)
    for k,c in enumerate(kcols):
        for j,x in c.items():U[j][k]=x
    width=len(kcols)
    assert count+width==4096
    prow={}
    pivots=[]
    original_rows=[]
    def relation(row,tag):
        row={j:z for j,z in row.items() if any(z)}
        original=row.copy()
        while row:
            j=min(row)
            a,b=row[j]
            prior=prow.get(j)
            if prior is None:
                n=pow((a*a+b*b)%prime,-1,prime)
                prow[j]={k:((x*a+y*b)*n%prime,(y*a-x*b)*n%prime) for k,(x,y) in row.items()}
                pivots.append((tag,j,(a,b)))
                original_rows.append(original)
                break
            for k,(x,y) in prior.items():
                u,v=row.get(k,(0,0))
                s=((u-a*x+b*y)%prime,(v-a*y-b*x)%prime)
                if any(s):row[k]=s
                else:row.pop(k,None)
    for r in range(16):
        for s in range(r,16):
            for m in range(256):
                r0={r*width+k:z for k,z in U[256*s+m].items()}
                if r!=s:r0.update({s*width+k:z for k,z in U[256*r+m].items()})
                relation(r0,("anti",r,s,m))
    anti=len(pivots)
    plain_rad=defaultdict(list)
    for f,r,s,a,b,c,d in g["terms"]:
        if f&3:
            assert 16<=r<s<32
            plain_rad[f].append((r-16,s-16,mod((a,b),prime),mod((c,d),prime)))
    for f,rr in sorted(plain_rad.items()):
        for m in range(256):
            z={}
            for r,s,a,b in rr:
                for k,(x,y) in U[256*s+m].items():
                    j=r*width+k
                    u,v=z.get(j,(0,0))
                    z[j]=((u+a*x-b*y)%prime,(v+a*y+b*x)%prime)
            relation(z,("four_form",f,m))
    second=len(pivots)==16*width
    chosen=[j for _,j,_ in pivots]
    pd=np.zeros((len(pivots),len(pivots),2),dtype=np.int64)
    for i,d in enumerate(original_rows):
        pd[i]=[d.get(j,(0,0)) for j in chosen]
    qr,qc,det=rank(pd,prime)
    assert qr==qc==list(range(len(pivots))) and any(det)
    full=count==4096
    result={"schema":"11d-ordinary-null-scale-G4-kernel-controls-Rarita-v1",
            "prime":prime,"full_four_form_quotient_dimension":len(forms),
            "strictly_transverse_four_form_test_rows":len(transverse),
            "tested_on_all_active_spin_module_coordinates":256,"nonempty_matrix_rows":len(rows),
            "active_matrix_rank":count,"active_matrix_columns":4096,
            "blocks":proofs,"scale_Rarita_radical_word_counts":radical_counts,
            "G4_zero_forces_all_radical_derivatives_to_kill_scale":full,
            "first_prolongation_columns":16*width,"antisymmetric_prolongation_rank":anti,
            "combined_prolongation_rank":len(pivots),"prolongation_pivot_rows":pivots,
            "prolongation_selected_minor_determinant":det,
            "verified_transverse_kernel_basis_in_field":kcols,
            "G4_zero_forces_every_pair_of_radical_derivatives_to_kill_scale":second,
            "strict_Rarita_scale_output_has_radical_degree_at_least":None if not second else 16,
            "G4_zero_forces_strict_Rarita_zero":full,
            "input_hashes":{"G4":sha(p.four_form),"Rarita":sha(p.rarita_scale),"Clifford":sha(p.tables)},
            "scope":"For the strict scale readouts at pure null p. The first G4 equations constrain every radical derivative of the scale, in each active spin module. The derivative of these equations constrains each row of the radical Hessian. The antisymmetry rows and remaining scale-only G4 rows then test that Hessian. If injective, the original scale is supported in radical degrees at least 15, and each tested Rarita word, containing a radical derivative, starts in degree 16."}
    with p.out.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print("Null ordinary scale active matrix rank",count,"of 4096; block sizes",sorted(set(t["size"] for t in proofs)))
    print("Null scale radical Hessian ranks",anti,"then",len(pivots),"of",16*width)


if __name__=="__main__":
    main()
