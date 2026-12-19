#!/usr/bin/env python3
"""Project the exact order-zero source head to the physical null boost eigenspace."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from reconstruct_high_frame_source_head import encode,verify_heads
from stage_frozen_frame28_top_rarita import raw_h_bases,literal_source,scaled_add,digest
from seal_corrected_77_vertex_parity import add
from verify_frozen_physical_A3_socle_head import gamma_word

ALL=(1<<32)-1


def project(rows,raw,spin_weight,expect):
    by=defaultdict(dict)
    for word,col,num,den in rows:
        for a,s,z in raw[col]:
            add(by[word],(a,s),Q(z*num,den))
    out={}
    counts=Counter()
    for word,data in by.items():
        # The operator coefficient basis has weight -1 on the 16 active labels and
        # +1 on the 16 radical labels. The raw vector index of H is upper.
        exterior=word.bit_count()-2*(word&65535).bit_count()
        keep={}
        for (axis,s),c in data.items():
            remaining=expect-exterior-spin_weight[s]
            if axis>=2:
                if remaining==0:
                    add(keep,(axis,s),c)
            elif remaining in (-2,2):
                add(keep,(axis,s),c/2)
                add(keep,(1-axis,s),-Q(remaining,4)*c)
        actual={}
        for (a,s),z in keep.items():
            if a:
                col=(a-1)*32+s
                out[word,col]=z
                counts[((ALL^word)>>16).bit_count()]+=1
                for x,y,k in raw[col]:
                    add(actual,(x,y),k*z)
        assert actual==keep
    return out,dict(sorted(counts.items()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("input",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args()
    rc=a.root/"physical-fk-pure-primitive-source-20261119"
    files={k:rc/v for k,v in (("charge","null-clifford-section-complete-fixture.json"),
              ("metric","null-metric-clifford-fixture.json"),("plan","strict-A3-formal-plan.bin"))}
    head=json.loads(a.input.read_bytes())
    assert all(head["input_sha256"][k]==digest(v) for k,v in files.items())
    cl=json.loads(files["charge"].read_bytes())
    m=json.loads(files["metric"].read_bytes())
    raw=raw_h_bases(cl)
    g=cl["gamma_columns"]
    weight=[]
    for i,(s,_) in enumerate(cl["C_inverse_columns"]):
        t,z=gamma_word(g,(0,1),s)
        assert t==s and z==(1 if i<16 else -1)
        weight.append(z)
    for mask,s,n,d in head["physical_top_spinor"]:
        a0=mask.bit_length()-1
        t,z=gamma_word(g,(0,1),s)
        assert a0>=2 and t==s and z==1
    mraw=list(exact_raw_metric_columns(cl,m))
    magic=literal_source(cl,files["plan"].read_bytes())
    h28,stats28=project(head["H28_head"],raw,weight,1)
    h30,stats30=project(head["H30_head"],raw,weight,1)
    assert h28 and h30
    q=lambda rows:{tuple(k):Q(n,d) for *k,n,d in rows}
    verify_heads(cl,magic,mraw,m["h_component_labels"],raw,h28,h30,
                 q(head["pure_clifford_wedge_square_jet"]),
                 q(head["metric_conjugate_derivative_jet"]))
    head["H28_head"]=encode(h28)
    head["H30_head"]=encode(h30)
    head["boost_projector"]=dict(previous_head_sha256=digest(a.input),eigenvalue=1,
         PBW_coefficient_active_radical_weights=[-1,1],H28_radical_complement_distribution=stats28,
         H30_radical_complement_distribution=stats30,
         unchanged_full_A3_and_metric_leading_checks=True)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"source-head.json").write_text(json.dumps(head,indent=2,sort_keys=True)+"\n")
    print("Boost eigenspace projection replayed its complete literal top heads:",len(h28),len(h30),stats28,stats30)


if __name__=="__main__":
    main()
