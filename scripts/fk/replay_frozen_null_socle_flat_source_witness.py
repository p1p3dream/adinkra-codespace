#!/usr/bin/env python3
"""Replay a two-entry frozen source through literal, uncollected matter words."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from replay_frozen_full_null_physical_lift import PLAN_SHA, quotient_psi
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word


def apply_raw_word(seq, state, z):
    for d in reversed(seq):
        dest=state^(1<<(d//2))
        old,p=derivative(d,dest)
        assert old==state
        z=mul(z,p)
        state=dest
    return state,z


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","witness","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    cfile=mt/"null-clifford-section-complete-fixture.json"
    mfile=mt/"null-metric-clifford-fixture.json"
    plan=mt/"strict-A3-formal-plan.bin"
    assert sha(plan)==PLAN_SHA
    cl=json.loads(cfile.read_bytes())
    metric=json.loads(mfile.read_bytes())
    data=json.loads(a.witness.read_bytes())["explicit_nonzero_flat_A3_source_witness"]
    g,c=cl["gamma_columns"],cl["C_inverse_columns"]
    frame=[[] for _ in range(11)]
    phases=((1,0),(0,1),(-1,0),(0,-1))
    for entry in data["input"]:
        z=entry["integer_coefficient"]
        z=tuple(z*x for x in phases[entry["coefficient_power_of_i"]%4])
        for v,s,h in entry["literal_frame_support"]:
            frame[v].append((s,entry["Fock_state"],tuple(h*x for x in z)))
    h={}
    raw=list(exact_raw_metric_columns(cl,metric))
    for v in range(1,11):
        for s,m,z in frame[v]:
            for (d,o),q in raw[(v-1)*32+s].items():
                if d>=16:
                    continue
                f,x=apply_raw_word((d,),m,z)
                for part,coef in enumerate(x):
                    accum(h,(o,f,part),q*coef)
    assert not h

    def Gamma(mask,s):
        r,coef=c[s]
        u,sign=gamma_word(g,tuple(j for j in range(11) if mask>>j&1),r)
        return u,-coef*sign*(-1 if mask&1 else 1)

    out={}
    words=0
    blob=plan.read_bytes()
    for mask,kind,k,l,v,axis,b in struct.iter_unpack("<7i",blob[12:]):
        if kind==2 or kind==1 and axis not in (0,1):
            continue
        for s,m,z in frame[v]:
            f,x=Gamma(l,s)
            if f>=16:
                continue
            if kind==1:
                todo=[((f,),b*x)]
            else:
                todo=[]
                for e in range(16):
                    d,y=Gamma(k,e)
                    if d<16:
                        todo.append(((d,e,f),2*b*x*y))
            for seq,coef in todo:
                j,u=apply_raw_word(seq,m,z)
                for part,factor in enumerate(u):
                    accum(out,(mask,j,part),coef*factor)
                words+=1
    expected={}
    for mask,j,tag,coef in data["raw_A3_form_mask_Fock_state_inverse_i_power_integer_coefficient"]:
        for part,z in enumerate(phases[-tag%4]):
            accum(expected,(mask,j,part),coef*z)
    assert out==expected and out
    form_masks=sorted(sum(1<<v for v in q) for q in combinations(range(11),3))
    for mask,j,component in out:
        assert mask&3 in (1,2)
        assert out[mask,j,component]==out[mask^3,j,component]
    x=np.zeros((165,256,2),dtype=np.int64)
    for (mask,j,z),coef in out.items():
        x[form_masks.index(mask),j,z]=coef
    p15,p16,_=quotient_psi(cl,form_masks,np.zeros((165,16,256,2),dtype=np.int64),x)
    assert not p15.any() and not p16.any()
    receipt={"schema":"11d-frozen-socle-flat-matter-explicit-native-word-replay-v1",
             "source_receipt_sha256":sha(a.witness),
             "literal_inputs":{k:sha(v) for k,v in (("clifford",cfile),("metric",mfile),("A3",plan))},
             "explicit_source_Fock_coefficients":len(data["input"]),"literal_word_actions":words,
             "nonzero_literal_A3_coefficients":len(out),"metric_zero":True,
             "four_form_curvature_zero":True,"derived_Rarita_curvature_zero":True}
    a.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(receipt)


if __name__=="__main__":
    main()
