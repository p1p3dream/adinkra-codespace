#!/usr/bin/env python3
"""Verify block separation and exhibit an actual flat matter lift on the socle."""
import argparse
from ctypes import CDLL,c_void_p,c_long,c_ulong
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_null_socle_source_preimage import (
    get_chart, matrix, mapped, stage, templates,
)
from lift_frozen_flat_a3_radical_rank import lift
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_next_frame_fock import BUCKETS


def certify_output_weights(rows,metric):
    dims={}
    index={tuple(symbol):i for i,symbol in enumerate(metric["h_component_labels"])}
    h=lambda a,b:rows.get(index[a,b],{})
    for w,r in (
        (4,axpy(axpy(dict(h(0,0)),h(0,1),2),h(1,1))),
        (-4,axpy(axpy(dict(h(0,0)),h(0,1),-2),h(1,1))),
        (0,axpy(dict(h(0,0)),h(1,1),-1)),
    ):
        dims[w]=dims.get(w,0)+int(bool(r))
    for j in range(2,11):
        p=axpy(dict(h(0,j)),h(1,j))
        n=axpy(dict(h(0,j)),h(1,j),-1)
        dims[2]=dims.get(2,0)+int(bool(p))
        dims[-2]=dims.get(-2,0)+int(bool(n))
        for k in range(j,11):
            dims[0]+=int(bool(h(j,k)))
    return {w:n for w,n in dims.items() if n}


def literal_one(rows,tags,x,b,p):
    values={}
    for key,t,r in rows:
        z=np.zeros(16,dtype=np.int64)
        for (j,m),c in r.items():
            idx,f=mapped(m,b,p,tags[j],t)
            z[idx]+=c*f*x[16*j:16*(j+1)]
        for k,y in enumerate(z):
            if y:
                fock=BUCKETS[b^(t>>1),1-p][k]
                values[key,int(fock),t&1]=int(y)
    return values


def witness(lib,cl,metric,wire,h_rank):
    tags,h,q,A=templates(cl,metric,wire,-1)
    assert not q and A
    hs,aa=stage(h,tags),stage(A,tags)
    ns=lib.frozen_socle_left_nullspace
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long]
    ns.restype=c_long
    p=2147483647
    for b,parity in ((0,0),(0,1),(1,0)):
        R=matrix(hs,tags,b,parity)
        S=matrix(aa,tags,b,parity).astype(np.int64)
        nc=R.shape[1]
        rank=next(x["ranks"][0] for x in h_rank["blocks"] if x["sector"]==[b,parity])
        buf=np.empty((nc-rank,nc),dtype=np.uint64)
        t=np.ascontiguousarray(R.T)
        actual=ns(t.ctypes.data,t.shape[0],t.shape[1],p,buf.ctypes.data,len(buf))
        assert actual==len(buf)
        assert (int(np.max(np.abs(S)))*nc)*(p-1)<2**63
        for u in buf:
            if not np.any((S@u.astype(np.int64))%p):
                continue
            parts=[lift(int(x),p) for x in u]
            den=lcm(*(z for _,z in parts))
            x=np.array([a*(den//z) for a,z in parts],dtype=np.int64)
            bound=int(np.max(np.abs(x)))*max(sum(abs(z) for z in rr.values()) for _,_,rr in hs+aa)
            assert bound<2**63
            assert not literal_one(hs,tags,x,b,parity)
            assert not literal_one(stage(q,tags),tags,x,b,parity)
            out=literal_one(aa,tags,x,b,parity)
            assert out
            source=[]
            chart=get_chart(cl,-1)
            for k,y in enumerate(x):
                if y:
                    j,f=divmod(k,16)
                    ms=BUCKETS[b^(tags[j]>>1),parity]
                    source.append({"boost_frame_ordinal":j,"literal_frame_support":chart[j][1],
                                   "Fock_state":int(ms[f]),
                                   "integer_coefficient":int(y),"coefficient_power_of_i":-(tags[j]&1)})
            raw_out=[list(key)+[z] for key,z in sorted(out.items())]
            return {"Fock_sector":[b,parity],"input":source,
                    "raw_A3_form_mask_Fock_state_inverse_i_power_integer_coefficient":raw_out,
                    "max_integer_accumulation_bound":bound,"metric_coefficients_zero":True,
                    "flat_A3_and_derived_Rarita_curvatures_zero":True}
    raise ValueError("no nonzero flat matter image witness")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","rank_receipt","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    paths={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(paths[k].read_bytes()) for k in ('clifford','metric'))
    wire=paths['A3_plan'].read_bytes()
    r=json.loads(a.rank_receipt.read_bytes())
    assert r['input_sha256']=={k:sha(v) for k,v in paths.items()}
    blocks=r['boost_blocks']
    assert set(blocks)=={'-3','-1','1','3'}
    proof={}
    for w in (-3,-1,1,3):
        tags,h,q,A=templates(cl,metric,wire,w)
        weights=certify_output_weights(h,metric)
        assert set(weights)=={w+1},(w,weights)
        proof[str(w)]={"metric_output_weight":w+1,"nonzero_weighted_metric_templates":weights[w+1],
                       "A3_literal_rows":len(A),"A3_flat_constraints":len(q)}
    for x in blocks.values():
        assert x["metric_and_flat_A3_constraints"]["exact"] and x["metric_and_literal_A3"]["exact"]
    total=sum(x['metric_and_flat_A3_constraints']['rank'] for x in blocks.values())
    literal=sum(x['metric_and_literal_A3']['rank'] for x in blocks.values())
    cols=320*256
    out={"schema":"11d-frozen-null-socle-source-quotient-exact-v1","rank_receipt_sha256":sha(a.rank_receipt),
         "weight_separation":proof,"source_columns_including_scale":321*256,
         "scale_isolated_by_exact_metric_trace":256,
         "known_vector_gauge_dimension":11*256,
         "kernel_dimension_with_metric_zero":cols-total,
         "kernel_dimension_modulo_known_vector_gauges":cols-total,
         "ordinary_curvature_kernel_dimension":cols-total+11*256,
         "source_invisible_to_literal_metric_and_A3_dimension":cols-literal,
         "reachable_nonzero_flat_A3_subspace_dimension":literal-total,
         "explicit_nonzero_flat_A3_source_witness":witness(CDLL(str(a.library)),cl,metric,wire,
                                               blocks['-1']['metric_and_flat_A3_constraints'])}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k!='explicit_nonzero_flat_A3_source_witness'})


if __name__=='__main__':
    main()
