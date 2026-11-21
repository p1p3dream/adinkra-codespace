#!/usr/bin/env python3
"""Compile the two explicit source heads through t-linear literal extraction."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from stage_frozen_frame28_top_rarita import ALL,raw_h_bases,literal_source,scaled_add

SIG=(-1,)+(1,)*10


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def slots(mask,n=32):
    return [j for j in range(n) if (mask>>j)&1]


def left(mask,order,a,max_order=1):
    bit=1<<a
    repeats=bool(mask&bit)
    if repeats and (order>=max_order or a>=16):
        return None
    return mask^bit,order+int(repeats),(-1)**((mask>>(a+1)).bit_count())


def assemble(cl,metric,wire,head,max_order=1):
    denom=lcm(*(row[-1] for row in head))
    raw=raw_h_bases(cl)
    by_v=defaultdict(dict)
    met=list(exact_raw_metric_columns(cl,metric))
    labels=metric["h_component_labels"]
    metric16={}
    for word,i,re,den in head:
        x=re*(denom//den)
        for a,s,w in raw[i]:
            add(by_v[a],(word,s),w*x)
        for (a,j),v in met[i].items():
            q=16*v
            assert q.denominator==1
            if t:=left(word,0,a,max_order):
                mask,order,sign=t
                add(metric16,(order,mask,*labels[j]),sign*x*int(q))
    gamma,cinv,gc,_,_=literal_source(cl,wire)

    @lru_cache(None)
    def cubic(word,k,f):
        out={}
        u=left(word,0,f,max_order)
        if not u:
            return out
        fword,fo,fs=u
        for e in slots(ALL^fword) + (slots(fword&65535) if fo<max_order else []):
            eword,eo,es=left(fword,fo,e,max_order)
            d,sg=gc(k,e)
            if t:=left(eword,eo,d,max_order):
                z,o,ds=t
                add(out,(o,z),fs*es*ds*sg)
        return out

    ar=defaultdict(dict)
    for m,kind,k,l,v,a,c in struct.iter_unpack("<7i",wire[12:]):
        if v not in by_v or kind==2 or (kind==1 and a not in (0,1)):
            continue
        out=ar[m]
        for (word,s),src in by_v[v].items():
            f,z=gc(l,s)
            if kind==0:
                scaled_add(out,cubic(word,k,f),2*z*c*src)
            elif t:=left(word,1,f,max_order):
                w,o,sign=t
                add(out,(o,w),sign*z*c*src)

    d_ar=defaultdict(dict)
    for m,row in ar.items():
        for (o,w),v in row.items():
            for a in slots(ALL^w) + (slots(w&65535) if o<max_order else []):
                k,j,sign=left(w,o,a,max_order)
                s,phase=cinv[a]
                add(d_ar[j,k],(m,s),v*sign*phase)
    psi23760={}
    for (o,w),col in d_ar.items():
        y=t_gamma(gamma,t_gamma(gamma,col))
        trace=w_metric(gamma,t_gamma(gamma,y))
        result={k:-660*v for k,v in y.items()}
        scaled_add(result,trace,44)
        for (m,s),value in result.items():
            add(psi23760,(o,w,m.bit_length()-1,s),value)
    flat_ar={(o,w,m):v for m,rows in ar.items() for (o,w),v in rows.items()}
    top_x={k:Q(v,denom) for k,v in d_ar[0,ALL].items()}
    return denom,metric16,flat_ar,psi23760,top_x


def d_apply(rows,func,gamma):
    out={}
    for key,val in rows.items():
        o,w,*labels=key
        for a in range(32):
            if t:=left(w,o,a):
                m,p,sg=t
                add(out,(p,m,a,*labels),sg*val)
    return out


def metric_rule(h,v,cl):
    gamma=cl["gamma_columns"]
    charge={i:(j,s) for j,(i,s) in enumerate(cl["C_inverse_columns"])}
    out=d_apply(h,None,gamma)
    for (o,w,b,s),value in v.items():
        for a in range(11):
            z,zs=gamma[a][s]
            alpha,c=charge[z]
            r,t=sorted((a,b))
            add(out,(o,w,alpha,r,t),-value*Q(1,2)*SIG[a]*zs*c*(2 if a==b else 1))
    return out


def gamma_word(gamma,seq,s):
    z=1
    for a in reversed(seq):
        s,d=gamma[a][s]
        z*=d
    return s,z


def spinor_rule(h,ar,v,cl):
    gamma=cl["gamma_columns"]
    out=d_apply(v,None,gamma)
    # Metric connection in the previously verified normalized target law:
    # d v = -(1/2) Gamma^[ab] (p_a h_b - p_b h_a) + Q(p wedge A)/12.
    for (order,w,b,c),coeff in h.items():
        if order:
            continue
        ab=[(b,c)] if b==c else [(b,c),(c,b)]
        for mu,j in ab:
            for a in (0,1):
                if a==j:
                    continue
                for alpha in range(32):
                    s,z=gamma_word(gamma,(a,j),alpha)
                    add(out,(1,w,alpha,mu,s),Q(1,2)*z*coeff)
    for (order,w,m),coeff in ar.items():
        if order:
            continue
        for a in (0,1):
            if (m>>a)&1:
                continue
            axes=slots(m|(1<<a),11)
            wedge_sign=(-1)**sum(x<a for x in axes)
            for mu in range(11):
                for d in range(32):
                    s,z=gamma_word(gamma,(mu,*axes),d)
                    add(out,(1,w,d,mu,s),Q(1,12)*SIG[mu]*wedge_sign*z*coeff)
                    if mu in axes:
                        j=axes.index(mu)
                        s,z=gamma_word(gamma,axes[:j]+axes[j+1:],d)
                        add(out,(1,w,d,mu,s),-Q(1,4)*wedge_sign*(-1)**j*z*coeff)
    return out


def quotient_metric(rows):
    out={}
    for (o,w,d,a,b),v in rows.items():
        assert o in (1,2)
        s=(-1)**((a==0)+(b==0))
        aa,bb=sorted((a or 1,b or 1))
        add(out,(o,w,d,aa,bb),s*(2 if a!=b and aa==bb else 1)*v)
    return out


def quotient_spinor(rows):
    out={}
    for (o,w,d,a,s),v in rows.items():
        assert o in (1,2)
        add(out,(o,w,d,a or 1,s),(-1 if a==0 else 1)*v)
    return out


def counts(rows):
    c=Counter((k[0],k[1].bit_count()) for k,v in rows.items() if v)
    return [{"order":o,"exterior":e,"nonzero":v} for (o,e),v in sorted(c.items())]


def enc(rows):
    return [[*k,Q(v).numerator,Q(v).denominator] for k,v in sorted(rows.items())]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("directory",type=Path)
    args=p.parse_args()
    rl,o=args.root,args.directory
    d=rl/"physical-fk-pure-primitive-source-20261119"
    head=json.loads((o/"source-head.json").read_bytes())
    files=dict(charge=d/"null-clifford-section-complete-fixture.json",
               metric=d/"null-metric-clifford-fixture.json",plan=d/"strict-A3-formal-plan.bin")
    assert all(digest(p)==head["input_sha256"][k] for k,p in files.items())
    cl,metric=(json.loads(files[k].read_bytes()) for k in ("charge","metric"))
    wire=files["plan"].read_bytes()
    hs=[assemble(cl,metric,wire,head[k]) for k in ("H28_head","H30_head")]
    q=lambda rows: {tuple(k):Q(a,b) for *k,a,b in rows}
    goal=q(head["physical_top_spinor"])
    assert all(o==1 for o,*_ in hs[0][1])
    assert all(o==1 for o,*_ in hs[1][2]) and all(o==1 for o,*_ in hs[1][3])
    assert hs[0][-1] == q(head["pure_clifford_wedge_square_jet"])
    assert { (1<<a,s):Q(v,hs[0][0]*23760) for (o,_,a,s),v in hs[0][3].items()
             if not o} == {k:-4*w for k,w in goal.items()}
    # In the normalized physical Fock variables the combination is
    # h=-i h28 + h30/2, A=A28/2+i A30/4,
    # v=-P(d A)/2. Keep the exact real and imaginary parts separate.
    hparts=[];aparts=[];vparts=[]
    for pos,(den,h,a,psi,_) in enumerate(hs):
        hparts.append({k:Q(c,16*den)*(-1 if pos==0 else Q(1,2)) for k,c in h.items()})
        aparts.append({k:Q(c,den)*(Q(1,2) if pos==0 else Q(1,4)) for k,c in a.items()})
        vparts.append({k:Q(c,23760*den)*(-Q(1,4) if pos==0 else -Q(1,8)) for k,c in psi.items()})
    f=[metric_rule(hparts[1],vparts[0],cl),metric_rule(hparts[0],vparts[1],cl)]
    rev=[spinor_rule(hparts[1],aparts[0],vparts[0],cl),
         spinor_rule(hparts[0],aparts[1],vparts[1],cl)]
    assert all(k[0]==1 for p in f+rev for k in p)
    fbar=[quotient_metric(z) for z in f]
    vbar=[quotient_spinor(z) for z in rev]
    # A correct leading normalization and a nontrivial curvature require a
    # nonzero zeroth-order physical v. Do not assert the order-one source lift.
    assert goal and (any(fbar) or any(vbar))
    payload=dict(h_real=enc(hparts[1]),h_imag=enc(hparts[0]),A_real=enc(aparts[0]),
                 A_imag=enc(aparts[1]),v_real=enc(vparts[0]),v_imag=enc(vparts[1]),
                 metric_residual_real=enc(fbar[0]),metric_residual_imag=enc(fbar[1]),
                 reverse_residual_real=enc(vbar[0]),reverse_residual_imag=enc(vbar[1]))
    pack=o/"intrinsic-head-and-Ward-residuals.json.gz"
    pack.write_bytes(gzip.compress(json.dumps(payload,separators=(",",":")).encode(),mtime=0))
    out=dict(schema="11d-literal-high-frame-first-uncurled-residual-v1",
        input_sha256={k:digest(p) for k,p in files.items()},head_sha256=digest(o/"source-head.json"),
        residual_archive_sha256=digest(pack),full_zeroth_order_uncurled_zero=True,
        metric_first_order_residual_after_gauge={"real":counts(fbar[0]),"imaginary":counts(fbar[1])},
        reverse_first_order_residual_after_gauge={"real":counts(vbar[0]),"imaginary":counts(vbar[1])},
        residual_scope="One exact literal S0 choice, with S1=0. Nonzero residuals are not an obstruction to S1 or to changing S0.")
    (o/"sealed.json").write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
