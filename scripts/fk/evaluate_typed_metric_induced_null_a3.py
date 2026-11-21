#!/usr/bin/env python3
"""Evaluate the pinned strict typed A3 operator on the exact null metric lift."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import struct

from solve_descendant_reduced_null_module import FIBRES, derivative, dot, mul
from stage_dual_strict_threeform_gauge import dual_lift
from verify_descendant_prolongation_certificate import sha
from verify_descendant_reduced_null_physical import accum, gamma_word
from verify_typed_metric_reduced_null_physical_lift import metric_output, metric_source
from weight5_fourform_templates import patterns, template


def parts(payload, device):
    assert payload[:8] == b"FKDUA301"
    n0,n1,n2=struct.unpack_from("<3I",payload,8)
    size=20+384+2*11*11*32
    gamma=payload[20:404]
    assert payload[404:size]==dual_lift(gamma)
    assert len(payload)==size+24*(n0+n1+n2)
    source=iter(struct.iter_unpack("<6i",payload[size:]))
    tables=[[next(source) for _ in range(n)] for n in (n0,n1,n2)]
    cases=([(0,k,l,e) for k,l,e in patterns(0)]
           +[(1,k,l,e) for k,l,e in patterns(1)]+[(2,3,0,())])
    for slot,row in enumerate(device["five_potential_columns"]):
        expected=[[],[],[]]
        for c,z in zip(device["columns_in_legacy_template"],row):
            if z:
                kind,_,_,edges=cases[c]
                head=template((0,1,2),kind,edges) if kind!=2 else [(7,0,11,11,1)]
                expected[kind].extend((slot,k,l,v,p,z*m) for k,l,v,p,m in head)
        assert all([r for r in tables[i] if r[0]==slot]==expected[i] for i in range(3))
    return gamma,cases


def compile_operator(gamma, cases, device, coefficients):
    gamma=struct.unpack("384b",gamma)

    def g(a,s):
        return gamma[a*32+s-1] if s>0 else -gamma[a*32-s-1]

    @lru_cache(None)
    def word(mask,j):
        s=g(11,j+1)
        for a in reversed(range(11)):
            if mask & (1<<a):
                s=g(a,s) if a else -g(a,s)
        return s

    @lru_cache(None)
    def desc(d,e,f):
        sign=(-1)**((d<e)+(d<f)+(e<f))
        return (1<<d)^(1<<e)^(1<<f),sign

    chosen=Counter()
    for c,spec in zip(coefficients,device["five_potential_columns"]):
        for j,v in zip(device["columns_in_legacy_template"],spec):
            chosen[j]+=c*v
    self_count=0
    all_rows=[]
    for f in combinations(range(11),3):
        row=Counter()
        for j,c in sorted(chosen.items()):
            if not c:
                continue
            kind,_,_,edges=cases[j]
            # Scale zero; only the typed H columns participate.
            if kind==2:
                continue
            for k,l,v,p,z in template(f,kind,edges):
                if v==0:
                    continue
                if kind==1 and p not in (0,1):
                    continue
                self_count+=1
                for fund in range(32):
                    ch=g(11,fund+1)
                    a=word(l,abs(ch)-1)
                    d=abs(a)-1
                    if d>=16:
                        continue
                    hcol=(v-1)*32+fund
                    factor=(1 if a*ch>0 else -1)*z*c
                    if kind==1:
                        # Twice the operator. q = i p/2, and p0=p1=1.
                        row[hcol,1<<d]+=factor
                    else:
                        for e in range(16):
                            w=word(k,e)
                            u=abs(w)-1
                            if u>=16:
                                continue
                            mask,sg=desc(u,e,d)
                            row[hcol,mask]+=2*sg*(1 if w>0 else -1)*factor
        all_rows.append((sum(1<<a for a in f),{k:z for k,z in row.items() if z}))
    return all_rows,self_count


def evaluate(rows,H):
    by_source=[[] for _ in range(320)]
    for mask,row in rows:
        for (slot,word),c in row.items():
            by_source[slot].append((mask,word,c))

    @lru_cache(maxsize=None)
    def right_action(m,mask):
        phase=(1,0)
        while mask:
            d=mask.bit_length()-1
            mask^=1<<d
            m,s=derivative(d,m)
            phase=mul(phase,s)
        return m,phase

    values=[{} for _ in range(FIBRES)]
    # Monomial action is a signed bit flip, so source and target fibres
    # differ by XOR of the parity of the derivative at each Fock bit.
    @lru_cache(maxsize=None)
    def flip(word):
        x=0
        while word:
            d=word.bit_length()-1
            word^=1<<d
            x^=1<<(d//2)
        return x

    for n,h in enumerate(H):
        for slot,v in h.items():
            for mask,word,c in by_source[slot]:
                m=n^flip(word)
                ni,phase=right_action(m,word)
                assert ni==n
                # Cubic D or qD produces a common i, since H is normalized
                # by 1/sqrt(i) and D_raw=sqrt(i)d.
                accum(values[m],mask,mul(mul(phase,(0,1)),v),Q(c,2))
    return values


def direct_evaluate(cl, cases, device, coefficients, source):
    """Apply each ordered derivative without Clifford-word collection."""
    gamma=cl["gamma_columns"]
    charge={r:(d,s) for d,(r,s) in enumerate(cl["C_inverse_columns"])}
    h=[{} for _ in range(11)]
    for m,fibre in enumerate(source):
        for k,z in fibre.items():
            a,s=divmod(k,32)
            t,c=charge[s]
            h[a+1][m,t]=(c*z[0],c*z[1])

    @lru_cache(None)
    def raised(mask,s):
        j,c=charge[s]
        axes=tuple(a for a in range(11) if mask>>a & 1)
        d,sign=gamma_word(gamma,axes,j)
        return d,c*sign*(-1 if 0 in axes else 1)

    @lru_cache(None)
    def apply_one(l,v):
        pulled={}
        for s in range(32):
            d,c=raised(l,s)
            if d>=16:
                continue
            for m in range(FIBRES):
                n,p=derivative(d,m)
                if (n,s) in h[v]:
                    accum(pulled,m,mul(p,h[v][n,s]),c)
        return pulled

    @lru_cache(None)
    def apply_three(k,l,v):
        inner=apply_one(l,v)
        result={}
        for e in range(16):
            d,c=raised(k,e)
            if d>=16:
                continue
            for m in range(FIBRES):
                n,q=derivative(d,m)
                o,r=derivative(e,n)
                if o in inner:
                    accum(result,m,mul(mul(q,r),inner[o]),c)
        return result

    output=[{} for _ in range(FIBRES)]
    for f in combinations(range(11),3):
        mask=sum(1<<a for a in f)
        for alpha,span in zip(coefficients,device["five_potential_columns"]):
            if not alpha:
                continue
            for j,beta in zip(device["columns_in_legacy_template"],span):
                if not beta:
                    continue
                kind,_,_,edges=cases[j]
                if kind==2:
                    continue
                for k,l,v,p,z in template(f,kind,edges):
                    if v==0:
                        continue
                    if kind==0:
                        vals,scale=apply_three(k,l,v),alpha*beta*z
                    elif p in (0,1):
                        vals,scale=apply_one(l,v),Q(alpha*beta*z,2)
                    else:
                        continue
                    for m,x in vals.items():
                        accum(output[m],mask,(-x[1],x[0]),scale)
    return output


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","seed","jet","spec","terms","output"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--metric",type=Path)
    a=ap.parse_args()
    paths=[a.descendant,a.clifford,a.physical,a.seed,a.jet,a.spec,a.terms]
    data,cl,physical,seed,jet,device=(json.loads(f.read_bytes()) for f in paths[:6])
    assert seed["input_sha256"]=={p.name:sha(p) for p in paths[:3]}
    assert device["input_sha256"]==sha(a.terms)
    payload,cases=parts(a.terms.read_bytes(),device)
    compact=[(j+1)*s for table in cl["gamma_columns"] for j,s in table]
    assert list(struct.unpack("384b",payload)[:352])==compact
    assert list(struct.unpack("384b",payload)[352:])==[-(j+1)*s for j,s in cl["C_inverse_columns"]]
    coeff=jet["linear_combination_of_raw_potentials_and_exact"]
    assert coeff==[1,0,0,1,81776]
    psi,coord,H=metric_source(data,cl,physical,seed)
    rows,templates=compile_operator(payload,cases,device,coeff)
    values=evaluate(rows,H)
    assert direct_evaluate(cl,cases,device,coeff,H)==values
    # A nonzero typed mutation rules out a vacuous zero operator: a
    # transverse gamma-traceless vector-spinor on one Fock basis state.
    gamma=cl["gamma_columns"]
    s,c=gamma_word(gamma,(3,2),0)
    mtest=[{} for _ in range(FIBRES)]
    mtest[1]={32:(1,0),64+s:(-c,0)}
    mutated=evaluate(rows,mtest)
    assert any(mutated) and direct_evaluate(cl,cases,device,coeff,mtest)==mutated
    out={
        "schema":"11d-typed-H-induced-null-A3-v1","input_sha256":{f.name:sha(f) for f in paths},
        "strict_A3_combination":coeff,"component_real_imag_rows":2*165*FIBRES,
        "operator_nonzero_cells":sum(len(r) for _,r in rows),"template_records_seen":templates,
        "independent_ordered_word_replay":True,
        "gamma_traceless_input_mutation_nonzero":sum(map(len,mutated)),
        "values":[[m,mask,r.numerator,r.denominator,i.numerator,i.denominator]
                  for m,row in enumerate(values) for mask,(r,i) in sorted(row.items())],
    }
    if a.metric is not None:
        metric=json.loads(a.metric.read_bytes())
        alternate=[{k:z for k,row in enumerate(coord) if any(z:=dot(row,p))} for p in psi]
        alt_a=evaluate(rows,alternate)
        assert direct_evaluate(cl,cases,device,coeff,alternate)==alt_a
        alt_h=metric_output(cl,alternate,metric)
        assert not any(alt_a) and not any(alt_h)
        out.update(other_Spin9_metric_input="H_raw=v/sqrt(i)",
                   other_Spin9_metric_A3_nonzero_entries=0,
                   other_Spin9_metric_h_nonzero_entries=0,
                   metric_fixture_sha256=sha(a.metric))
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k!="values"}))
    print("nonzero Fock A3 cells",len(out["values"]))


if __name__=="__main__":
    main()
