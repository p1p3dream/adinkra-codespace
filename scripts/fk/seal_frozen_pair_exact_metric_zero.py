#!/usr/bin/env python3
"""Check the full literal metric residual on the reconstructed rational bases."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_frozen_pair_metric_residual import GAMMA_PIN, METRIC_PIN, compose, direct_control, setup


def run(stage,basis,clifford,metric):
    cl=clifford.read_bytes(); me=metric.read_bytes()
    assert sha256(cl).hexdigest()==GAMMA_PIN and sha256(me).hexdigest()==METRIC_PIN
    W,C,A,B,chart,scale=setup(json.loads(cl),json.loads(me))
    challenge=direct_control(A,B,W,C,chart)
    kinds=json.loads((stage/"manifest.json").read_bytes())
    raw=basis.read_bytes(); bases=json.loads(raw)
    assert bases["stage_sha256"]==sha256((stage/"manifest.json").read_bytes()).hexdigest()
    l1=max(sum(abs(c) for _,c in x["integral_entries"]) for b in bases["bands"].values() for x in b["rational_basis"])
    maximum=max(int(np.max(np.abs(m),initial=0)) for z in (W,C) for m in (z.real,z.imag))
    bound=maximum*l1
    base=1<<(bound.bit_length()+1)
    assert base>2*bound

    def packed(Z):
        return [[tuple((int(k),int(Z[d,h,k].real)+base*int(Z[d,h,k].imag))
                       for k in np.flatnonzero(Z[d,h])) for d in range(32)] for h in range(320)]
    w,c=packed(W),packed(C)
    @lru_cache(maxsize=1<<15)
    def op(m,h):
        return tuple(compose(m,h,w,c))

    results={}
    name=bases["sector"]
    for r,x in sorted(bases["bands"].items(),key=lambda t:int(t[0])):
        assert x["matrix_sha256"]==kinds["bands"][r]["sha256"]
        labels=json.loads((stage/f"g{r}-labels.json").read_bytes())
        coords=labels[f"input_masks_frame_{'weyl' if name=='Einstein' else 'rarita'}"]
        entries=keys=nonzero=0
        for col in x["rational_basis"]:
            z=defaultdict(int)
            for j,h in col["integral_entries"]:
                m,f,b=coords[j]
                for k,l,v in op(m,f):
                    z[k,l,b]+=h*v
                    entries+=1
            keys+=len(z)
            nonzero+=sum(bool(v) for v in z.values())
        print(name,r,len(x["rational_basis"]),keys,nonzero,flush=True)
        results[r]={"exact_source_columns":len(x["rational_basis"]),"metric_signed_updates":entries,
                    "literal_metric_rows_checked":keys,"nonzero_metric_rows":nonzero}
    return {"schema":"11d-frozen-pair-rational-metric-residual-v1","sector":name,
            "basis_sha256":sha256(raw).hexdigest(),"integer_metric_normalization":scale,
            "gaussian_pack_base":base,"absolute_row_real_and_imaginary_bound":bound,
            "independent_direct_double_curl_checks":challenge,"bands":results,
            "exact_metric_residual_is_zero":not any(z["nonzero_metric_rows"] for z in results.values()),
            "matter_curvatures_checked":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("stage","basis","clifford","metric","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    result=run(a.stage,a.basis,a.clifford,a.metric)
    with a.output.open("x") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")
