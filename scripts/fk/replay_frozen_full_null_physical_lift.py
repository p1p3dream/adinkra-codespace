#!/usr/bin/env python3
"""Replay the normalized physical full-null lift with one missing radical."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from solve_descendant_prolongations import add,axpy
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word, metric_trials, paths, physical_fields
from verify_primitive_curvature_local_resolution import clifford


PLAN_SHA="39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
PARITY=np.array([(-1)**m.bit_count() for m in range(256)],dtype=np.int64)


def read_trial_coefficients(trial):
    sol=trial["relative_normalization_test"]
    assert sol["normalized_simultaneous_matter_lift"] and sol["remaining_complex_parameters"]==0
    pairs=[[Q(v) for v in z] for z in sol["witness_input_coefficients_with_shared_phase_removed"]]
    assert len(pairs)==3 and not any(i for _,i in pairs)
    den=lcm(*(r.denominator for r,_ in pairs))
    # This replay leaves the unscaled A plan at the sign opposite to the
    # target. The field normalization 2i/sqrt(i) supplies the final minus.
    return np.array([int(-den*r) for r,_ in pairs],dtype=np.int64),den


def compile_plan(cl,wire,labels):
    assert wire[:8]==b"FKSTRA31"
    assert len(wire)==12+28*struct.unpack_from("<i",wire,8)[0]
    gamma,ch=cl["gamma_columns"],cl["C_inverse_columns"]
    by=[[] for _ in range(11)]
    for j,(v,s,t,w) in enumerate(labels):
        by[v].append((s,j,2))
        by[0].append((t,j,w))
        by[1].append((t,j,w))

    @lru_cache(None)
    def G(mask,s):
        k,c=ch[s]
        k,w=gamma_word(gamma,tuple(a for a in range(11) if mask>>a&1),k)
        return k,-c*w*(-1 if mask&1 else 1)

    @lru_cache(None)
    def shape(seq):
        radical=[i for i,d in enumerate(seq) if d>=16]
        if len(radical)>1:
            return None
        distinguished=radical[0] if radical else -1
        a=[d for d in seq if d<16]
        power=sum(x<y for i,x in enumerate(a) for y in a[i+1:])
        if radical:
            power+=len(seq)-1-distinguished
        m=0
        for d in a:
            m^=1<<d
        return (seq[distinguished]-16 if radical else -1),m,(-1)**power

    out={}
    for mask,kind,k,l,v,axis,c in struct.iter_unpack("<7i",wire[12:]):
        if kind==2 or (kind==1 and axis not in (0,1)):
            continue
        for s,j,h in by[v]:
            f,x=G(l,s)
            if kind==1:
                r,m,sn=shape((f,))
                add(out,(mask,j,r,m),h*c*x*sn)
            else:
                for e in range(32):
                    d,y=G(k,e)
                    hit=shape((d,e,f))
                    if hit:
                        r,m,sn=hit
                        add(out,(mask,j,r,m),2*h*c*x*y*sn)
    return out


def exact_A(field,forms,terms):
    fi={m:j for j,m in enumerate(forms)}
    outs=[np.zeros((165,16,256,2),dtype=np.int64),
          np.zeros((165,256,2),dtype=np.int64)]
    vals={}
    for j,row in enumerate(field):
        r,m=np.nonzero(np.any(row!=0,axis=2))
        vals[j,-1]=(r,m,row[r,m])
        for a in range(16):
            m=np.flatnonzero(np.any(row[a]!=0,axis=1))
            vals[j,a]=(None,m,row[a,m])
    cap=max(abs(int(field.min())),abs(int(field.max())))
    bound=cap*sum(abs(x) for x in terms.values())
    assert bound<2**63
    for (mask,j,r,word),c in terms.items():
        eta,m,x=vals[j,r]
        if not len(m):
            continue
        seq=tuple(d for d in range(15,-1,-1) if word>>d&1)
        dest,re,im=action(seq)
        out=dest[m]
        f=c*PARITY[m] if r>=0 else c
        pr,pi=f*re[m],f*im[m]
        y,z=x.T
        if r<0:
            np.add.at(outs[0][fi[mask],:,:,0],(eta,out),pr*y-pi*z)
            np.add.at(outs[0][fi[mask],:,:,1],(eta,out),pr*z+pi*y)
        else:
            np.add.at(outs[1][fi[mask],:,0],out,pr*y-pi*z)
            np.add.at(outs[1][fi[mask],:,1],out,pr*z+pi*y)
    return outs,bound


def quotient_A(forms,arr):
    src={m:i for i,m in enumerate(forms)}
    rep=[m for m in forms if not m&1]
    out=[]
    for m in rep:
        a=arr[src[m]]
        if m&2:
            a=a-arr[src[m^3]]
        out.append(a)
    return rep,np.array(out)


def quotient_psi(cl,forms,arr15,arr16):
    gamma=cl["gamma_columns"]
    ch=cl["C_inverse_columns"]
    t=lambda x:clifford(gamma,x,False)
    w=lambda x:clifford(gamma,x,True)
    q15=np.zeros((320,16,256,2),dtype=np.int64)
    q16=np.zeros((320,256,2),dtype=np.int64)
    cap=max(1,int(np.abs(arr15).max()),int(np.abs(arr16).max()))
    bound=0
    for i,mask in enumerate(forms):
        if not arr15[i].any() and not arr16[i].any():
            continue
        for d,(s,c) in enumerate(ch):
            q=t(t({(mask,s):c}))
            split={k:-15*v for k,v in q.items()}
            axpy(split,w(t(q)),1)
            # Quotient represents e0=-e1 in the vector slot.
            quot={}
            for (axis,sp),z in split.items():
                if axis==1:
                    add(quot,sp,-z)
                else:
                    add(quot,(axis.bit_length()-2)*32+sp,z)
            if not quot:
                continue
            bound+=sum(abs(v) for v in quot.values())*cap
            assert bound<2**63
            if d<16:
                src,re,im=action((d,))
                z15=arr15[i][:,src]
                pr,pi=re[src],im[src]
                zr=z15[:,:,0]*pr-z15[:,:,1]*pi
                zi=z15[:,:,0]*pi+z15[:,:,1]*pr
                a16=arr16[i,src]
                rr=a16[:,0]*pr-a16[:,1]*pi
                ri=a16[:,0]*pi+a16[:,1]*pr
                for k,c in quot.items():
                    q15[k,:,:,0]+=c*zr
                    q15[k,:,:,1]+=c*zi
                    q16[k,:,0]+=c*rr
                    q16[k,:,1]+=c*ri
            else:
                a15=arr15[i,d-16]*PARITY[:,None]
                for k,c in quot.items():
                    q16[k]+=c*a15
    return q15,q16,bound


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("trial",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    fs=paths(a.results)
    data={k:json.loads(v.read_bytes()) for k,v in fs.items()}
    h,A,v=physical_fields(fs,data)
    q15,q16,bank,scale,common,labels,_,_=metric_trials(a.results,data,h,A)
    report=json.loads(a.trial.read_bytes())
    assert report["input_sha256"]=={k:sha(path) for k,path in fs.items()}
    normalized=report["first_radical_deficit_trial"]
    NUM,DEN=read_trial_coefficients(normalized)
    for row in (normalized["top_matter_replay"]["transverse_A3_output_ratios_after_removing_common_phase"],
                normalized["top_Rarita_replay"]["strict_Rarita_output_ratios_after_removing_common_phase"]):
        assert sum(int(n)*Q(r) for n,(r,i) in zip(NUM,row,strict=True))==-DEN
        assert sum(int(n)*Q(i) for n,(r,i) in zip(NUM,row,strict=True))==0
    norm=sum(abs(int(n)) for n in NUM)
    for q in (bank,q15,q16):
        assert max(abs(int(q.min())),int(q.max()))*norm < 2**63
    for q in (q15,q16):
        assert not np.einsum("...jp,j->...p",q,NUM,optimize=False).any(), "metric curvature residual"
    field=np.einsum("...jp,j->...p",bank,NUM,optimize=False)
    plan=a.results/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    assert sha(plan)==PLAN_SHA
    forms=sorted(sum(1<<x for x in abc) for abc in combinations(range(11),3))
    operator=compile_plan(data["clifford"],plan.read_bytes(),labels)
    print({"matter_operator_terms":len(operator),"phase_and_input_denominator":2*scale*DEN},flush=True)
    (A15,A16),bound=exact_A(field,forms,operator)
    _,g15=quotient_A(forms,A15)
    m,g16=quotient_A(forms,A16)
    assert not g15.any()
    expected=np.zeros((120,256,2),dtype=np.int64)
    ix={k:j for j,k in enumerate(m)}
    for f,raw in enumerate(A):
        for k,(r,i) in raw.items():
            expected[ix[k],f]=[int(-DEN*scale*r),int(-DEN*scale*i)]
    assert np.array_equal(g16,expected)
    print({"A15_is_pure_gauge":True,"A16_matches_physical":True},flush=True)

    p15,p16,b2=quotient_psi(data["clifford"],forms,A15,A16)
    assert not p15.any()
    expected=np.zeros((320,256,2),dtype=np.int64)
    for f,raw in enumerate(v):
        for k,(r,i) in raw.items():
            expected[k,f]=[int(1080*DEN*scale*r),int(1080*DEN*scale*i)]
    assert np.array_equal(p16,expected)
    mainroot=a.results/"physical-fk-pure-primitive-source-20261119"
    hm=mainroot/"reduced-null-physical-typed-metric-lift.json"
    ha=mainroot/"reduced-null-physical-typed-H-induced-A3-v3.json"
    hproof=json.loads(hm.read_bytes())
    aproof=json.loads(ha.read_bytes())
    assert hproof["metric_equations_verified_over_Qi"]==16896
    assert not aproof["values"] and aproof["independent_ordered_word_replay"]
    out={"schema":"11d-matched-source-full-null-physical-lift-v1",
         "input_sha256":{k:sha(v) for k,v in {**fs,"strict_plan":plan,
                                             "normalized_trial":a.trial,
                                             "metric_top":hm,"metric_top_zero_A3":ha}.items()},
         "matter_input":{"grade":29,"radical_degree":15,"trial_numerators":NUM.tolist(),
                         "common_denominator":DEN,
                         "shared_field_factor":"2i/sqrt(i) on rational trial tensors"},
         "metric_input":{"grade":31,"radical_degree":16,"formula":"-i Gamma^0 v/(2 sqrt(i))"},
         "scale":0,"strict_A3_ordered_terms":len(operator),
         "A3_top_and_lower_chart_cells":int((g15.size+g16.size)//2),
         "Rarita_top_and_lower_chart_cells":int((p15.size+p16.size)//2),
         "all_matter_source_metric_classes_zero":True,
         "A3_and_Rarita_lower_radical_outputs_pure_gauge":True,
         "A3_and_Rarita_top_outputs_exact_physical_classes":True,
         "metric_top_matches_physical":True,
         "closed_primitive_curvature_zero_by_physical_descendant_identity":True,
         "signed_bounds":{"A3":bound,"Rarita":b2},
         "scope":"An on-shell simultaneous lift on the full null radical algebra, as a physical curvature-class witness, not an off-shell F or a source lift of independent ordinary gauges."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
