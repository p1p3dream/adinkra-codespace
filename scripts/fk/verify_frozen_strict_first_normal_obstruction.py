#!/usr/bin/env python3
"""Exact q^2 test of a top-radical strict three-form gauge."""

import argparse
import ctypes as ct
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import numpy as np

from check_frozen_flat_a3_radical_rank import PIN, blocks, make_masks, xor
from lift_frozen_flat_a3_radical_rank import lift


def add(out,k,v):
    v+=out.get(k,0)
    if v:
        out[k]=v
    else:
        out.pop(k,None)


def axpy(out,p,f=1):
    for k,z in p.items():
        add(out,k,z*f)
    return out


def mul(p,f):
    return axpy({},p,f)


def derivative(src,normal):
    """Left d, coefficients r_rad d_active in ascending order, no sqrt(i)."""
    z={}
    for (m,r,a),x in src.items():
        for s in range(32):
            bit=1<<(s%16)
            if s<16:
                has=bool(r&bit)
                if has != bool(normal):
                    continue
                c=(-1)**((r&(bit-1)).bit_count())
                add(z,(m,s,r^bit,a),x*c*(Q(-1,4) if normal else 1))
            elif not normal:
                c=(-1)**(r.bit_count()+(a&(bit-1)).bit_count())
                add(z,(m,s,r,a^bit),x*c)
    return z


def wedge(p,form):
    out={}
    for a,c in p.items():
        bit=1<<a
        for k,v in form.items():
            m,*labels=k
            if not m&bit:
                add(out,(m|bit,*labels),c*v*(-1)**((m&(bit-1)).bit_count()))
    return out


def slash(g,p,form):
    out={}
    for a,c in p.items():
        for (m,s,r,w),v in form.items():
            t,sg=g[a][s]
            add(out,(m,t,r,w),c*v*sg)
    return out


def gamma_action(g,form,wr=False,trans=False):
    out={}
    for a in range(2 if trans else 0,11):
        bit=1<<a
        for (m,s,r,w),v in form.items():
            if bool(m&bit)==wr:
                continue
            t,sg=g[a][s]
            add(out,(m^bit,t,r,w),v*sg*(-1)**((m&(bit-1)).bit_count()+int(wr and a==0)))
    return out


def left_kernel(m,n,p,fun,expected_hash):
    r,c=m.shape
    buf=np.zeros((n,r),dtype=np.uint64)
    assert fun(m.ctypes.data,r,c,p,buf.ctypes.data,n)==n
    reconstructed=[]
    for row in buf:
        z=[lift(int(x),p) for x in row]
        den=lcm(*(b for _,b in z))
        reconstructed.append([a*(den//b) for a,b in z])
    z=np.asarray(reconstructed,dtype=np.int64)
    assert hashlib.sha256(z.T.astype("<i8").tobytes()).hexdigest()==expected_hash
    assert 144*int(np.abs(z).max())<2**62
    assert not (z@m).any()
    return z


def first_residual(g,pair):
    n={0:Q(-1,2),1:Q(1,2)}
    p={0:1,1:1}
    t9=lambda x:gamma_action(g,x,trans=True)
    T=lambda x:gamma_action(g,x)
    W=lambda x:gamma_action(g,x,wr=True)
    J=lambda x:gamma_action(g,t9(x),wr=True,trans=True)
    lit=lambda x:axpy(mul(T(T(x)),15),W(T(T(T(x)))),-1)

    top=(1<<16)-1
    C={(sum(1<<i for i in pair),top,0):1}
    y_a=t9(derivative(C,False))
    assert all(s>=16 for _,s,_,_ in y_a)
    ny=slash(g,n,y_a)
    x_r=mul(axpy(mul(ny,8),J(ny),-1),Q(1,16))
    b={}
    for (m,s,r,w),v in x_r.items():
        assert 0<=s<16 and r==top
        add(b,(m,top^(1<<s),w),v*(-1)**s)
    bder=derivative(b,False)
    assert {k:v for k,v in bder.items() if k[1]<16}==x_r
    x_a={k:v for k,v in bder.items() if k[1]>=16}
    residual=axpy(slash(g,p,t9(derivative(C,True))),x_a)
    axpy(residual,J(x_a),-1)
    assert all(s>=16 and r.bit_count()==15 for _,s,r,_ in residual)

    # Independently verify the *literal*, rather than reduced, gravitino.
    # q^0 A=p wedge C; q^1 A=(n/2) wedge C + p wedge n wedge b.
    a0=wedge(p,C)
    a1=axpy(mul(wedge(n,C),Q(1,2)),wedge(p,wedge(n,b)))
    psi0=lit(derivative(a0,False))
    psi1=lit(axpy(derivative(a0,True),derivative(a1,False)))
    curl1=axpy(wedge(p,psi1),wedge(n,psi0),Q(1,2))
    want=axpy(mul(residual,-30),J(residual),3)
    assert not wedge(p,psi0)
    assert curl1==wedge(p,want)
    return b,residual


def verify(root,library):
    fixture=root/"physical-fk-unchanged-descendant-prolongation-20261119"/"global-translation-20261119.json"
    raw=fixture.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PIN
    data=json.loads(raw)
    g=data["gamma_columns"]
    for s in range(32):
        for t in range(32):
            ab=data["translation_i_coefficients"][s][t]
            assert sum(ab[:2])==2*int(s==t and s>=16)
            assert Q(ab[1]-ab[0],2)==-int(s==t and s<16)

    out=root/"physical-dual-typed-first-local-gauge-20261119"
    rank_path=out/"frozen-flat-A3-null-radical-exact.json"
    d14=next(x for x in json.loads(rank_path.read_bytes())["degrees"] if x["radical_degree"]==14)
    assert d14["rank"]==2175 and d14["lifted_independent_left_kernel_dimension"]==129
    fun=ct.CDLL(str(library)).frozen_flat_a3_left_nullspace
    fun.argtypes=[ct.c_void_p,ct.c_long,ct.c_long,ct.c_ulong,ct.c_void_p,ct.c_long]
    fun.restype=ct.c_long
    rorder={ (1<<i,m):j for j,(i,m) in enumerate((i,m) for i in range(2,11) for m,_ in make_masks(15)) }
    shift=[v[0][0] for v in g]
    pairs=list(combinations(range(2,11),2))
    slots={}
    b0=None
    for pair in pairs:
        b,residual=first_residual(g,pair)
        if pair==(2,3):
            b0=b
        for (m,s,r,w),v in residual.items():
            i=m.bit_length()-1
            assert m==1<<i
            sector=xor(k for k in range(16) if r>>k&1) ^ (s&15) ^ shift[i]
            slots.setdefault(sector,{}).setdefault((pair,w),{})[rorder[m,r]]=v
    selected=None
    entries=[]
    offset=0
    for (sector,M),proof in zip(blocks(g,14),d14["certificates"],strict=True):
        assert proof["xor"]==sector
        Z=left_kernel(M,proof["count"],proof["lift_prime"],fun,proof["integer_basis_sha256"])
        for (pair,word),rr in sorted(slots[sector].items()):
            for k,row in enumerate(Z):
                value=sum(rr[i]*int(row[i]) for i in rr)
                if value:
                    entries.append([offset+k,pairs.index(pair),word,value.numerator,value.denominator])
                if value and pair==(2,3) and selected is None:
                    selected={"xor_sector":sector,"active_PBW_mask":word,"left_kernel_basis_index":k,
                              "pairing_num_den":[value.numerator,value.denominator]}
        offset+=len(Z)
    assert selected is not None, "the chosen top gauge has a first normal lift"
    assert b0 is not None and offset==129
    assert max(rec[2].bit_count() for rec in entries)==2
    op={
        "schema":"11d-top-transverse-strict-matter-first-normal-operator-v1",
        "input_form_labels":pairs,
        "output_cokernel_coordinates":offset,
        "coefficient_layout":["cokernel_row","input_twoform","ascending_active_PBW_mask","numerator","denominator"],
        "coefficient_records":entries,
    }
    return ({
        "schema":"11d-frozen-strict-first-normal-obstruction-v1",
        "scope":"Exact first-normal obstruction operator on top-radical transverse strict matter potentials, with an explicit nonextendible literal gauge.",
        "input_sha256":{str(k.relative_to(root)):hashlib.sha256(k.read_bytes()).hexdigest()
                        for k in (fixture,rank_path)},
        "null_gauge_top_transverse_twoform":[2,3],
        "radical_exterior_mask":(1<<16)-1,
        "starting_active_PBW_mask":0,
        "unique_degree15_normal_n_axis_correction_nonzero_coefficients":len(b0),
        "literal_Rarita_curl_q_linear_normalization_match":True,
        "grade14_correction_matrix_shape":[2304,4320],
        "grade14_correction_exact_rank":2175,
        "exact_left_kernel_basis_rows_verified":129,
        "full_first_order_obstruction_operator_shape_over_active_Clifford":[129,36],
        "full_operator_compared_to_literal_curl_basis_columns":36,
        "full_operator_active_PBW_degree_at_most":2,
        "full_operator_nonzero_records":len(entries),
        "operator_sha256":hashlib.sha256((json.dumps(op,separators=(",",":"))+"\n").encode()).hexdigest(),
        "separating_row":selected,
    },op)


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("results",type=Path)
    a.add_argument("flint_library",type=Path)
    a.add_argument("--output",type=Path)
    a.add_argument("--operator",type=Path)
    b=a.parse_args()
    receipt,operator=verify(b.results,b.flint_library)
    result=json.dumps(receipt,indent=2,sort_keys=True)+"\n"
    if b.output:
        b.output.write_text(result)
    else:
        print(result,end="")
    if b.operator:
        b.operator.write_text(json.dumps(operator,separators=(",",":"))+"\n")
