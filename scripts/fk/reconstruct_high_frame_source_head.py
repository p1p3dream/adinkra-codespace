#!/usr/bin/env python3
"""Exact literal source head for a null physical top-spinor direction."""

import argparse
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations
import json
from operator import xor
from pathlib import Path
from random import Random

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from solve_descendant_reduced_null_module import psi_embedding
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import (
    ALL, COMPLEMENTS, EXPANDED, TAIL, digest, exact_kernel, literal_source, raw_h_bases,
    scaled_add, top_jets,
)
from seal_corrected_77_vertex_parity import add, t_gamma


class Columns:
    """Rational echelon map with original source-column left inverse."""

    def __init__(self):
        self.piv={}
        self.sources=[]

    def add(self, vector, source):
        idx=len(self.sources)
        row={k:Q(v) for k,v in vector.items() if v}
        coef={idx:Q(1)}
        while row:
            k=min(row)
            if k not in self.piv:
                fac=1/row[k]
                self.piv[k]=({j:fac*v for j,v in row.items()},
                             {j:fac*v for j,v in coef.items()})
                self.sources.append(source)
                return True
            r,c=self.piv[k]
            s=-row[k]
            scaled_add(row,r,s)
            scaled_add(coef,c,s)
        return False

    def solve(self, target):
        row={k:Q(v) for k,v in target.items() if v}
        coeff={}
        while row:
            k=min(row)
            if k not in self.piv:
                return None
            r,c=self.piv[k]
            s=row[k]
            scaled_add(row,r,-s)
            scaled_add(coeff,c,s)
        out={}
        for i,q in coeff.items():
            scaled_add(out,self.sources[i],q)
        return out


def gxor(mask, shifts):
    return reduce(xor,(shifts[a] for a in range(11) if mask>>a&1),0)


def encode(rows):
    return [[*key, value.numerator,value.denominator] for key,val in sorted(rows.items())
            for value in (Q(val),) if value]


def metric_tag(d,rest):
    return (-1)**((rest>>(d+1)).bit_count())


def trace_source(cl,fixture,physical,index):
    _,embed=psi_embedding(fixture,physical)
    v={(1<<(i//32+1),i%32):row[index] for i,row in enumerate(embed) if index in row}
    assert v and all(not (mask&3) for mask,_ in v)
    assert not t_gamma(cl["gamma_columns"],v)
    return v


def h28_goal(cl, magic, metric, raw, psi, cap):
    shifts=[m[0][0] for m in cl["gamma_columns"]]
    charge=cl["C_inverse_columns"][0][0]
    tau, = {gxor(m,shifts)^s for m,s in psi}
    target=cliff_wedge(cl["gamma_columns"],cliff_wedge(cl["gamma_columns"],psi))
    assert all(gxor(m,shifts)^s==tau for m,s in target)
    reducer=Columns()
    rng=Random(2801)
    initial=COMPLEMENTS+EXPANDED+TAIL
    sets=list(dict.fromkeys(initial+[tuple(sorted(rng.sample(range(32),4))) for _ in range(cap)]))
    for count,comp in enumerate(sets,1):
        q=reduce(xor,comp)
        jets,rest=top_jets(cl,magic,comp)
        candidates=[(a-1)*32+(tau^q^charge^shifts[a]) for a in range(1,11)]
        mc=[]
        yc=[]
        for i in candidates:
            mc.append({(j,d):metric_tag(d,rest)*z for (d,j),z in metric[i].items()
                       if d in comp})
            col={}
            for a,s,f in raw[i]:
                scaled_add(col,jets[a][s],f)
            assert all(gxor(m,shifts)^s==tau for m,s in col)
            yc.append(col)
        _,ker=exact_kernel(mc)
        delta=0
        for z in ker:
            out={}
            for i,v in z.items():
                scaled_add(out,yc[i],v)
            delta+=reducer.add(out,{(rest,candidates[i]):v for i,v in z.items()})
        if delta and (source:=reducer.solve(target)) is not None:
            return source, dict(sector=tau,processed_complements=count,
                                exact_projected_image_rank=len(reducer.piv),
                                target_jet_entries=len(target)), target
        if count%50==0:
            print("H28 sector",tau,"packets",count,"rank",len(reducer.piv),flush=True)
    raise RuntimeError(f"pure H28 320 target not reached at exact sector rank {len(reducer.piv)}")


def h30_goal(cl,labels,metric,psi):
    shifts=[m[0][0] for m in cl["gamma_columns"]]
    tau, = {gxor(m,shifts)^s for m,s in psi}
    def goal():
        # Derivative spinor is already transported to fundamental by C^-1.
        out={}
        for (m,s),z in psi.items():
            b=m.bit_length()-1
            for a in range(11):
                u,d=cl["gamma_columns"][a][s]
                a0,b0=sorted((a,b))
                add(out,(a0,b0,u),z*d*(-1 if a==0 else 1)*(2 if a==b else 1))
        assert all((shifts[a]^shifts[b]^s)==tau for (a,b,s) in out)
        return out
    target=goal()
    reducer=Columns()
    cinv=cl["C_inverse_columns"]
    for count,comp in enumerate(combinations(range(32),2),1):
        q=comp[0]^comp[1]
        rest=ALL^sum(1<<i for i in comp)
        for a in range(1,11):
            i=(a-1)*32+(tau^q^shifts[a])
            rows={}
            for (d,j),v in metric[i].items():
                if d not in comp:
                    continue
                alpha,=set(comp)-{d}
                z,c=cinv[alpha]
                sign=metric_tag(d,rest)*metric_tag(alpha,rest|(1<<d))
                add(rows,(*labels[j],z),c*sign*v)
            assert all((shifts[a]^shifts[b]^s)==tau for (a,b,s) in rows)
            if reducer.add(rows,{(rest,i):1}) and (source:=reducer.solve(target)) is not None:
                return source, dict(sector=tau,processed_complements=count,
                                    exact_projected_image_rank=len(reducer.piv),
                                    target_metric_entries=len(target)),target
    raise RuntimeError("failed to find the exact H30 metric head")


def verify_heads(cl,magic,metric,labels,raw,h28,h30,want_x,want_h):
    metric_check={}
    x={}
    heads={}
    for (rest,i),coeff in h28.items():
        comp=tuple(k for k in range(32) if not ((rest>>k)&1))
        for (d,j),a in metric[i].items():
            if not ((rest>>d)&1):
                add(metric_check,(rest|(1<<d),j),metric_tag(d,rest)*a*coeff)
        if comp not in heads:
            heads[comp],base=top_jets(cl,magic,comp)
            assert rest==base
        for a,s,w in raw[i]:
            scaled_add(x,heads[comp][a][s],w*coeff)
    assert not metric_check and x==want_x
    got_h={}
    for (rest,i),q in h30.items():
        comp={k for k in range(32) if not ((rest>>k)&1)}
        for (d,j),a in metric[i].items():
            if d not in comp:
                continue
            alpha,=comp-{d}
            z,c=cl["C_inverse_columns"][alpha]
            sign=metric_tag(d,rest)*metric_tag(alpha,rest|(1<<d))
            add(got_h,(*labels[j],z),q*a*c*sign)
    assert got_h==want_h


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--column",type=int,default=0);p.add_argument("--cap",type=int,default=500)
    a=p.parse_args()
    r,o=a.root,a.out
    o.mkdir(parents=True,exist_ok=True)
    c=r/"physical-fk-pure-primitive-source-20261119"
    d=r/"physical-fk-unchanged-descendant-prolongation-20261119"
    paths=dict(charge=c/"null-clifford-section-complete-fixture.json",
               metric=c/"null-metric-clifford-fixture.json",
               plan=c/"strict-A3-formal-plan.bin",fixture=d/"prolongation-null-fixture.json",
               physical=d/"null-rational-maps-and-minors.json")
    data={k:json.loads(path.read_bytes()) for k,path in paths.items() if k!="plan"}
    cl=data["charge"]
    psi=trace_source(cl,data["fixture"],data["physical"],a.column)
    metric=list(exact_raw_metric_columns(cl,data["metric"]))
    labels=data["metric"]["h_component_labels"]
    raw=raw_h_bases(cl)
    magic=literal_source(cl,paths["plan"].read_bytes())
    h28,cert28,tx=h28_goal(cl,magic,metric,raw,psi,a.cap)
    h30,cert30,th=h30_goal(cl,labels,metric,psi)
    verify_heads(cl,magic,metric,labels,raw,h28,h30,tx,th)
    out=dict(schema="11d-literal-null-high-frame-source-head-v1",input_sha256={k:digest(v) for k,v in paths.items()},
             physical_top_spinor_basis_column=a.column,physical_top_spinor=encode(psi),
             H28_head=encode(h28),H30_head=encode(h30),
             pure_clifford_wedge_square_jet=encode(tx),metric_conjugate_derivative_jet=encode(th),
             exact_degree29_metric_zero=True,H28_certificate=cert28,H30_certificate=cert30,
             normalization=("H28 is normalized to transported doubled-table X=W^2 v; H30 to "
                            "transported d h=B(v). The two source packets are separately "
                            "rescalable to the fixed physical normalization."),
             scope="Exact literal p=0 head of a nonzero physical null direction. The t-linear source correction is not asserted.")
    (o/"source-head.json").write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
    print("Literal null source head exact:",cert28,cert30,"terms",len(h28),len(h30),flush=True)


if __name__=="__main__":
    main()
