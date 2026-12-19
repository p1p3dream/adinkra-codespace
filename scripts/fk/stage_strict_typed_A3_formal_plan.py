#!/usr/bin/env python3
"""Stage the certified strict H/scale A3 coefficient plan in all 165 rows."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct

from evaluate_typed_metric_induced_null_a3 import parts
from weight5_fourform_templates import template


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("spec","terms","gauge","jet","output","receipt"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    spec=json.loads(a.spec.read_bytes())
    strict=json.loads(a.gauge.read_bytes())
    jet=json.loads(a.jet.read_bytes())
    def sha(f):
        return sha256(f.read_bytes()).hexdigest()
    assert sha(a.terms)==spec["input_sha256"]==strict["input_sha256"]
    assert sha(a.gauge)==jet["strict_potential_receipt_sha256"]
    coeff=jet["linear_combination_of_raw_potentials_and_exact"]
    assert coeff==[1,0,0,1,81776]
    gauge_shift=strict["add_to_each_potential_the_exact_potential_multiples"]
    assert coeff[-1]==sum(x*y for x,y in zip(coeff,gauge_shift))
    _,cases=parts(a.terms.read_bytes(),spec)
    weights=Counter()
    for mul,line in zip(coeff,spec["five_potential_columns"]):
        for j,v in zip(spec["columns_in_legacy_template"],line):
            weights[j]+=mul*v
    result=[]
    for f in combinations(range(11),3):
        out=sum(1<<i for i in f)
        row=Counter()
        for j,c in sorted(weights.items()):
            if not c:
                continue
            kind,_,_,edges=cases[j]
            inputs=template(f,kind,edges) if kind!=2 else [(out,0,11,11,1)]
            for k,l,v,p,x in inputs:
                row[(kind,k,l,v,p)]+=c*x
        result.extend((out,*t,x) for t,x in sorted(row.items()) if x)
    assert len({r[0] for r in result})==165
    assert sum(r[1]==2 for r in result)==165
    raw=b"FKSTRA31"+struct.pack("<I",len(result))
    raw+=b"".join(struct.pack("<7i",*row) for row in result)
    a.output.write_bytes(raw)
    r={"schema":"11d-strict-typed-A3-formal-coefficient-plan-v1",
       "source_sha256":{f.name:sha(f) for f in (a.spec,a.terms,a.gauge,a.jet)},
       "plan_sha256":sha256(raw).hexdigest(),"all_A3_rows":165,"records":len(result),
       "record_layout":"seven signed little endian i32: output mask, kind, K mask, L mask, input-vector axis, p axis, coefficient",
       "operator_words":["(Gamma_K C)_{d e} (Gamma_L C)_{f s} D_d D_e D_f H_dual[v,s]",
                         "(i/2) p_axis (Gamma_L C)_{f s} D_f H_dual[v,s]",
                         "(Gamma_K C)_{d s} D_d D_s Psi"],
       "scope":"Certified strict potential on the typed auxiliary-extended source; not the uncorrected descendant."}
    a.receipt.write_text(json.dumps(r,indent=2)+"\n")
    print(json.dumps(r))


if __name__=="__main__":
    main()
