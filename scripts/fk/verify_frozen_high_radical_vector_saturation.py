#!/usr/bin/env python3
"""Certify that both high null heads are exhausted by the fixed vector gauge."""

import argparse
import json
from pathlib import Path
import struct

import numpy as np

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from solve_descendant_prolongations import Q,add,axpy
from solve_frozen_physical_high_radical_heads import operands
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_lowest_frame_hook import hook_rows,replay
from verify_frozen_null_next_frame_fock import read_rank,verify_mode
from verify_frozen_physical_A3_socle_head import gamma_word


def raw_gauge(g,x):
    """Build 11 P_dual(D Xi) in raw frame coordinates."""
    raw={}
    for v in range(11):
        for s in range(32):
            r={}
            add(r,s,11*x.get(v,0))
            for b,k in x.items():
                d,c=gamma_word(g,(b,v),s)
                add(r,d,-k*c*(-1 if b==0 else 1))
            if r:raw[v,s]=r
    return raw


def active_gauge(g,x,labels,weight):
    raw=raw_gauge(g,x)
    # Raise the vector null basis; classify the two homogeneous bands.
    boost=[-gamma_word(g,(0,1),s)[1] for s in range(32)]
    tagged={}
    for (v,s),r in raw.items():
        if v>=2:
            tagged[v,s,boost[s]]=r
    for s in range(32):
        a=raw.get((0,s),{})
        b=raw.get((1,s),{})
        for z in (1,-1):
            r=dict(b)
            axpy(r,a,-z)
            if r:tagged[1,s,boost[s]+2*z]=r
    assert all(w+2*int(d>=16)==weight for (_,_,w),r in tagged.items() for d in r)
    active={k:{d:c for d,c in v.items() if d<16} for k,v in raw.items()}
    active={k:v for k,v in active.items() if v}
    recon={}
    fact=1 if weight==3 else 2
    early=[]
    for v,s,t,c in labels:
        q={d:Q(y,fact) for d,y in active.get((v,s),{}).items()}
        early.append(q)
        for v_,s_,f in ((v,s,fact),(0,t,c),(1,t,-c)) if weight==1 else ((v,s,1),(0,t,-1)):
            axpy(recon.setdefault((v_,s_),{}),q,f)
    assert active=={k:v for k,v in recon.items() if v}
    return early


def zero_hook(rows,cols):
    for t,d,j,c,den in rows.values():
        accum={}
        for a,b,x in zip(d,j,c,strict=True):
            a=int(a)
            for f,v in cols[b].items():
                key=() if a==f else tuple(sorted((a,f)))
                add(accum,key,Q(int(x),den)*v*(-1 if a>f else 1))
        assert not accum
    return len(rows)


def verify_literal_metric_vector_arrow(root):
    mt=root/"physical-fk-pure-primitive-source-20261119"
    cf=mt/"null-clifford-section-complete-fixture.json"
    mf=mt/"null-metric-clifford-fixture.json"
    cl=json.loads(cf.read_bytes())
    m=json.loads(mf.read_bytes())
    p=[1,1]+[0]*9
    operands=list(exact_raw_metric_columns(cl,m))
    observed_factors=set()
    for b in range(11):
        h={}
        raw=raw_gauge(cl["gamma_columns"],{b:1})
        for v in range(1,11):
            for s in range(32):
                col=operands[(v-1)*32+s]
                for (d,j),x in col.items():
                    for f,y in raw.get((v,s),{}).items():
                        if d==f and d>=16:
                            continue
                        key=() if d==f else tuple(sorted((d,f)))
                        # Eq.(25) carries i; D D=i d d in the pinned algebra.
                        add(h,(j,key),-x*y*(-1 if d>f else 1))
        for j,(v,a) in enumerate(m["h_component_labels"]):
            if v==a:
                add(h,(j,()),-2*(-1 if a==0 else 1)*p[b])
        expect={(j,()): (p[a]*int(v==b)+p[v]*int(a==b))*(-1 if b==0 else 1)
                for j,(v,a) in enumerate(m["h_component_labels"])}
        expect={k:v for k,v in expect.items() if v}
        assert h.keys()==expect.keys()
        observed_factors.update(h[k]/v for k,v in expect.items())
    assert len(observed_factors)==1
    factor=next(iter(observed_factors))
    assert factor
    return {"columns":11,"full_degree2_exterior_terms_cancel":True,
            "literal_pure_gradient_factor":str(factor),"input_sha256":{"metric":sha(mf),"clifford":sha(cf)}}


def full_vector_hook_and_matter(root):
    geo=root/"physical-dual-typed-first-local-gauge-20261119"
    mt=root/"physical-fk-pure-primitive-source-20261119"
    cf=mt/"null-clifford-section-complete-fixture.json"
    x=geo/"hook-full-operands.bin"
    xr=geo/"dual-typed-first-local-kernel-receipt.json"
    cl=json.loads(cf.read_bytes())
    assert json.loads(xr.read_bytes())["full_device_input_sha256"]==sha(x)
    data=x.read_bytes()
    assert data[:8]==b"FKGRDV01"
    n2,n5,nv,ns,nh,nword,ne,_=struct.unpack_from("<8I",data,8)
    assert (n2,n5,nv,ns,nh,nword)==(605,5082,11,32,320,507)
    nz=(n2+n5)*32+1
    offsets=np.frombuffer(data,dtype="<u4",count=nz,offset=40)
    edges=np.frombuffer(data,dtype="<i4",count=ne*2,offset=40+nz*4).reshape(ne,2)
    coords=np.repeat(np.arange(nz-1,dtype=np.int64),np.diff(offsets))
    row,d=coords//32,coords%32
    free,c=edges.T
    checked=0
    for b in range(11):
        raw=raw_gauge(cl["gamma_columns"],{b:1})
        wire=np.zeros((2,320,2),dtype=np.int64)
        for h in range(320):
            v,s=divmod(h,32)
            rc=raw.get((v+1,s),{})
            assert len(rc)<=2
            for k,(f,z) in enumerate(rc.items()):
                wire[k,h]=(f,z)
        buf=np.zeros((n2+n5,497),dtype=np.int64)
        for phase_terms in wire:
            f,z=phase_terms[free].T
            keep=(z!=0) & ((d!=f) | (d<16))
            ds,fs=d[keep],f[keep]
            hi=np.maximum(ds,fs)
            code=np.where(ds==fs,496,hi*(hi-1)//2+np.minimum(ds,fs))
            val=c[keep]*z[keep]*np.where(ds>fs,-1,1)
            bound=int(np.abs(val).max(initial=0))*len(val)
            assert bound<2**62
            np.add.at(buf,(row[keep],code),val)
        assert not buf.any()
        checked+=(n2+n5)*497
    af=mt/"strict-A3-formal-plan.bin"
    seal=mt/"full-A3-gauge-gpu"/"gauge-seal.json"
    ar=json.loads(seal.read_bytes())
    assert ar["plan_sha256"]==sha(af) and ar["ordinary_vector_parameters"]==11
    assert ar["strict_A3_components"]==165 and ar["all_residuals_zero"]
    return {"literal_X2_X5_vector_gauge_exact_coefficient_checks":checked,
            "literal_A3_vector_gauge_all_PBW_coefficients":ar["all_exact_PBW_coefficients"],
            "literal_Rarita_vector_gauge_zero_from_projected_DA3":True,
            "input_sha256":{"hooks":sha(x),"hook_certificate":sha(xr),"strict_plan":sha(af),"strict_gauge_seal":sha(seal)}}


def validate_lower_and_global(geo,inputs):
    lf=geo/"null-lowest-frame-hook-20261119.json"
    mf=geo/"next-frame-fock-replay-typed-20261119.json"
    xf=geo/"null-next-frame-clifford-first-typed-20261119.json"
    gf=geo/"dual-typed-first-local-kernel-receipt.json"
    lo,mid,first,global_g=(json.loads(f.read_bytes()) for f in (lf,mf,xf,gf))
    hook=inputs["hooks"]
    assert lo["input_sha256"]["hook_operands"]==sha(hook)
    assert lo["input_sha256"]["null_derivatives"]==sha(inputs["null"])
    raw=lo["lowest_frame_basis_ordinals"]
    replay(hook_rows(hook,raw)[0],lo["isolated_derivatives"],raw)
    expected={k:sha(v) for k,v in inputs.items()}
    assert mid["literal_input_sha256"]==expected==first["input_sha256"]
    assert mid["metric_templates_in_raw_lower_H"] and mid["scale_isolated_by_literal_metric_trace"]
    assert len(mid["blocks"])==16 and mid["total_exact_basis_dimension"]==0
    assert all(x["rank"]==2304 and x["independent_dephased_minor"] for x in mid["blocks"])
    assert first["projected_frame_dimension"]==0
    assert global_g["full_device_input_sha256"]==sha(hook)
    assert global_g["metric_gradient_projection"]=="identity in the emitted basis"
    assert global_g["complete_exact_integer_hook_checks"]==31716399
    assert global_g["joint_riemann_x2_x5_kernel_dimension"]==11
    grades={}
    for w in (3,1,-1,-3):
        for k in range(17):
            grades.setdefault(2*k+w,[]).append([k,w])
    assert len(grades)==20 and sorted(grades)==list(range(-3,36,2))
    for grade,frame in grades.items():
        assert all(2*k+w==grade for k,w in frame)
        assert sorted(frame)==frame
    return {"worldline_grade_blocks":grades,"scale_effective_grade_shift":-1,
            "independently_verified_lowest_hook_unit_rows":len(raw),
            "exact_next_lower_kernel_dimension":0,
            "input_sha256":{f.name:sha(f) for f in (lf,mf,xf,gf)}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("flint",type=Path)
    a=p.parse_args()
    geo=a.results/"physical-dual-typed-first-local-gauge-20261119"
    metric_vector=verify_literal_metric_vector_arrow(a.results)
    hook_matter_vector=full_vector_hook_and_matter(a.results)
    modes={}
    for w in (3,1):
        files,L,tags,rows,m=operands(a.results,w)
        g=json.loads(files["gamma"].read_bytes())["gamma_columns"]
        polar=[{0:-1,1:1}] if w==3 else [{b:1} for b in range(2,11)]
        assert all(x.get(0,0)+x.get(1,0)==0 for x in polar)
        all_cols=[active_gauge(g,x,L,w) for x in polar]
        num=sum(zero_hook(rows,c) for c in all_cols)
        if w==3:
            assert all_cols==[[{s:11} for _,s,_,_ in L]]
            inj="Each active free slot is 11 d_s Xi, with d_s invertible."
        else:
            assert all(gamma_word(g,(0,0),s)==(s,-1) for s in range(32))
            # If the projected vector gauge is zero with Xi^0=0, its raw
            # time component says Gamma0 times the trace spinor is zero.
            # The unprojected transverse components then give d_s Xi^v=0.
            for b in range(2,11):
                for s in range(32):
                    t,y=g[0][s]
                    d,z=g[b][t]
                    assert gamma_word(g,(b,0),s)==(d,y*z)
            inj="Vanishing projected time component kills the trace spinor by invertibility of Gamma0; then each transverse d_s Xi^v vanishes."
        rank=geo/f"frozen-physical-actual-high-head-plus{w}-20261119.rank"
        r=read_rank(rank,len(tags)*16)
        target_rank=len(tags)*16-16*len(polar)
        assert all(z["rank"]==target_rank for z in r.values())
        blocks=[verify_mode(key,[],z,tags,rows,a.flint) for key,z in sorted(r.items())]
        assert all(z["independent_dephased_minor"] for z in blocks)
        modes[w]={"equations_replayed_on_gauge_PBW":num,"independent_minor_blocks":blocks,
                  "rank_sha256":sha(rank),"head_frame_columns":len(tags)*256,
                  "kernel_dimension":256*len(polar),"gauge_image_dimension":256*len(polar),
                  "injectivity":inj,"degree_raised_by_radical_terms":1,
                  "frame_labels":L,
                  "factored_active_gauge_slots":[[[j,d,q.numerator,q.denominator]
                                                for j,r in enumerate(c) for d,q in sorted(r.items())]
                                               for c in all_cols],
                  "literal_operands_sha256":{k:sha(v) for k,v in files.items()}}
        print({"weight":w,"gauge_saturates_exact_kernel":True,"mode_dimension":256*len(polar)},flush=True)
    lower=validate_lower_and_global(geo,files) # the +1 operands have exactly these four base files
    out={"schema":"11d-frozen-high-radical-vector-saturation-v1",
         "modes":modes,"reference_null_momentum":[1,1]+[0]*9,
         "literal_metric_vector_arrow":metric_vector,
         "literal_hook_and_matter_vector_arrow":hook_matter_vector,
         "lower_and_global_operands":lower,
         "grade29_radical_degree13_vector_polarization":"p raised",
         "grade29_radical_degree14_vector_polarizations":"nine transverse",
         "proof_scope":"Positive-boost leading heads of both full hooks on the minimal active module. Independent nonzero minors give kernel upper bounds; the explicit injective fixed vector gauge images give equal lower bounds."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
