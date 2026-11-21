#!/usr/bin/env python3
"""Recover the exact source-correction targets from the uncurled rows."""
import argparse
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
from compile_high_frame_first_momentum_head import add, enc, metric_rule, quotient_metric


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def dec(rows):
    return {tuple(k):Q(a,b) for *k,a,b in rows}


def d0(tensor):
    out = {}
    for (o,w,*coords),z in tensor.items():
        for d in range(32):
            if not (w>>d)&1:
                add(out,(o,w|(1<<d),d,*coords),z*(-1)**((w>>(d+1)).bit_count()))
    return out


def inverse_insertions(rhs,degree,momentum_order=1):
    out = {}
    for (order,word,d,*coords),v in rhs.items():
        assert order==momentum_order and word.bit_count()==degree+1
        if (word>>d)&1:
            sign=(-1)**((word>>(d+1)).bit_count())
            add(out,(order,word^(1<<d),*coords),sign*v/(32-degree))
    check=d0(out)
    if check!=rhs:
        err={k:check.get(k,0)-rhs.get(k,0) for k in check.keys()|rhs.keys()
             if check.get(k,0)!=rhs.get(k,0)}
        raise ValueError(f"exterior inverse fails in degree {degree}: {len(err)} rows; "
                         f"first {next(iter(sorted(err.items())))}")
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("directory",type=Path)
    a=p.parse_args()
    o=a.directory
    ch=a.root/"physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json"
    cl=json.loads(ch.read_bytes())
    sealed=json.loads((o/"sealed.json").read_bytes())
    payload=o/"intrinsic-head-and-Ward-residuals.json.gz"
    assert sealed["residual_archive_sha256"]==digest(payload)
    assert sealed["input_sha256"]["charge"]==digest(ch)
    data=json.loads(gzip.decompress(payload.read_bytes()))
    counts={}
    target={}
    for phase in ("real","imag"):
        f=dec(data["metric_residual_"+phase])
        reverse=dec(data["reverse_residual_"+phase])
        rv=inverse_insertions({k:-v for k,v in reverse.items()},30)
        # With h=0, metric_rule returns -B(v)/2.
        forward={k:-v for k,v in f.items()}
        for k,v in quotient_metric(metric_rule({},rv,cl)).items():
            add(forward,k,-v)
        assert {k[1].bit_count() for k in forward}<={28,30}
        hm27=inverse_insertions({k:v for k,v in forward.items() if k[1].bit_count()==28},27)
        hm29=inverse_insertions({k:v for k,v in forward.items() if k[1].bit_count()==30},29)
        target[phase]={"h27":enc(hm27),"h29":enc(hm29),"v30":enc(rv)}
        counts[phase]={k:len(rows) for k,rows in target[phase].items()}
    path=o/"uncurled-correction-targets.json"
    path.write_text(json.dumps(target,separators=(",",":"),sort_keys=True)+"\n")
    receipt=dict(schema="11d-literal-high-frame-source-correction-targets-v1",
       intrinsic_residuals_sha256=digest(payload),matrix_targets_sha256=digest(path),
       exact_target_counts=counts,
       reverse_and_forward_exterior_reinsertion_zero=True,
       h27_v30_are_one_coupled_source_block=True,
       h29_is_independent_second_source_block=True,
       scope="Exact required first-order potential classes for the chosen literal S0. Does not show simultaneous literal source membership.")
    (o/"correction-stage.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(json.dumps(counts,sort_keys=True))


if __name__=="__main__":
    main()
