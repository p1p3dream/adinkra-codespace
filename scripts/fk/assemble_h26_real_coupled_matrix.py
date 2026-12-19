#!/usr/bin/env python3
"""Recombine GPU quartet symbols in exact zero-metric H26 packets."""
import argparse
import json
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path

import numpy as np
from seal_corrected_77_vertex_parity import add,t_gamma,w_metric
from stage_frozen_frame28_top_rarita import ALL,digest,literal_source,scaled_add,top_jets
from stage_h26_coupled_symbol_probe import slots,bitmask,offsets,normalized_inputs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("target",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args()
    out=a.out
    m=json.loads((out/"requests.json").read_bytes())
    results=out/"quartic-output.i64"
    assert digest(results)==(out/"gpu-output.sha256").read_text().split()[0]
    assert digest(out/"quartic-requests.bin")==m["quartic_requests_sha256"]
    cl,raw,_,_,sh,cs,wire=normalized_inputs(a.root)
    rhs=a.target/"uncurled-correction-targets.json"
    assert digest(rhs)==m["targets_sha256"]
    rho=json.loads(rhs.read_bytes())["real"]["v30"]
    b={(ALL^w,v,s):Fraction(x,y) for _,w,v,s,x,y in rho}
    tau=m["sector"]
    target={(bitmask(q),v,offsets(q)^tau^sh[v]) for q in combinations(range(16),2)
            for v in range(2,11)}
    assert set(b)==target
    req={tuple(k):i for i,k in enumerate(m["requests"])}
    values=np.fromfile(results,dtype="<i8").reshape(m["request_count"],11)
    assert len(values)==len(req)
    magic=literal_source(cl,wire)
    gamma=cl["gamma_columns"]
    # Independent loop-order and exact projector checks on spread raw slots.
    samples=sorted({i*(len(values)-1)//17 for i in range(18)})
    for i in samples:
        mask,j=m["requests"][i]
        v,s=divmod(j,32)
        jets,_=top_jets(cl,magic,tuple(slots(mask)))
        x=t_gamma(gamma,t_gamma(gamma,jets[v][s]))
        z={k:-660*t for k,t in x.items()}
        scaled_add(z,w_metric(gamma,t_gamma(gamma,x)),44)
        expected=[0]*11
        assert all(w.bit_count()==1 for w,_ in z)
        for (w,d),coeff in z.items():
            ar=w.bit_length()-1
            assert d==offsets(slots(mask))^s^cs^sh[v]^sh[ar]
            expected[ar]+=coeff
        assert expected==values[i,:].tolist(),(i,expected,values[i,:])
    keys=sorted(target)
    row={k:i for i,k in enumerate(keys)}
    cols=[]
    term_norms=[]
    for comp,coef in m["packets"]:
        c=bitmask(comp)
        vec={}
        for pack in combinations(comp,4):
            I=bitmask(pack)
            omit=c^I
            phase=(-1)**sum(j>i for i in pack for j in slots(omit))
            x=offsets(pack)
            for i,z in coef:
                for v,s,w in raw[i]:
                    arr=values[req[I,v*32+s]]
                    for a,y in enumerate(arr):
                        if y:
                            t=x^s^cs^sh[v]^sh[a]
                            add(vec,(omit,a or 1,t),phase*z*w*int(y)*(-1 if a==0 else 1))
        assert set(vec)<=target,(comp,list(vec.keys()-target)[:4])
        if vec:
            fac=gcd(*vec.values())
            assert fac
            cols.append({row[k]:v//fac for k,v in vec.items()})
            term_norms.append(fac)
        else:
            cols.append({})
            term_norms.append(1)
    n,mr=len(cols),len(keys)
    matrix=np.zeros((n,mr),dtype="<i8")
    for j,v in enumerate(cols):
        for k,x in v.items():matrix[j,k]=x
    (out/"metric-null-v30.i64").write_bytes(matrix.tobytes())
    (out/"column-divisors.json").write_text(json.dumps(term_norms,separators=(",",":"))+"\n")
    for p0 in (257,509):
        rhs_values=[b[k].numerator*pow(b[k].denominator,-1,p0)%p0 for k in keys]
        residues=(matrix%p0).astype("<u2")
        (out/f"real-coupled-{p0}.u16c").write_bytes(residues.tobytes())
        with (out/f"real-coupled-aug-{p0}.u16c").open("wb") as fw:
            fw.write(residues.tobytes())
            fw.write(np.asarray(rhs_values,dtype="<u2").tobytes())
    check=dict(schema="11d-H26-real-coupled-probe-matrix-v1",rows=mr,columns=n,
        raw_spinor_symbol_checks=len(samples),nonzero_columns=sum(map(bool,cols)),
        raw_quartic_sha256=digest(results),stage_sha256=digest(out/"requests.json"),
        exact_coefficient_matrix_sha256=digest(out/"metric-null-v30.i64"),
        target_rows=keys,full_allowed_boost_3_sector_16_dimension=len(target),
        scope="Actual metric-zero sample image and complete projected target coordinate sector. Gauge, boost, exterior signs and exact integer recombination retained.")
    (out/"matrix.json").write_text(json.dumps(check,sort_keys=True,indent=2)+"\n")
    print({k:check[k] for k in ("rows","columns","nonzero_columns","raw_spinor_symbol_checks")})


if __name__=="__main__":
    main()
