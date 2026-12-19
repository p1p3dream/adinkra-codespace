#!/usr/bin/env python3
"""Build and recombine literal metric-zero H26 packets for the t^2 descendant."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from random import Random
import struct

import numpy as np

from compile_high_frame_first_momentum_head import enc
from materialize_high_frame_metric_tiles import apply_metric
from reconstruct_high_frame_source_head import gxor
from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest,literal_source
from stage_h26_coupled_symbol_probe import bitmask,h260,normalized_inputs,offsets,slots


def sample(old,canonical,cap,met,labels,raw,sh,cs):
    rng=Random(26062)
    anchors=sorted({tuple(slots(ALL^w)) for w,_ in canonical})
    rng.shuffle(anchors)
    packets=[(tuple(q),tuple(tuple(k) for k in v)) for q,v in old["packets"]]
    seen={q for q,_ in packets}
    for j in range(cap*4):
        r=(j//len(anchors))%4
        w=anchors[j%len(anchors)]
        act=rng.sample([d for d in range(16) if d not in w],3-r)
        rad=rng.sample(range(16,32),r)
        q=tuple(sorted((*w,*act,*rad)))
        if q in seen:
            continue
        seen.add(q)
        for v in h260(q,16,met,labels,raw,sh,cs):
            packets.append((q,tuple(tuple(k) for k in v)))
        if len(packets)>=cap:
            break
    return list(dict.fromkeys(packets))


def eligible(comp,k):
    a=[d for d in comp if d<16]
    return [bitmask(p) for p in combinations(a,6-k)]


def fixtures(d):
    required=d/"second-order/required-H26-A29.json"
    metric=d/"explicit-uncoupled-metric-H26-H28.json"
    ward=d/"boost-projected/uncurled-correction-targets.json"
    return required,metric,ward


def stage(root,d,o,cap):
    cl,raw,met,labels,sh,cs,wire=normalized_inputs(root)
    required,metric,ward=fixtures(d)
    t=json.loads(required.read_bytes())
    coords=t["complete_transverse_coordinates_in_raw_A3_XOR_sector"]
    assert t["first_gravity_targets_sha256"]==digest(ward)
    mb=json.loads(metric.read_bytes())
    seed=dec(mb["H26_imag"])
    base=d/"H26-real-block-sample"
    meta=json.loads((base/"requests.json").read_bytes())
    pk=sample(meta,coords,cap,met,labels,raw,sh,cs)
    req=defaultdict(set)
    def accumulate(comp,cols):
        c=bitmask(comp)
        for k in (3,4):
            for r in eligible(comp,k):
                req[c^r].update(32*a+s for i,z in cols for a,s,w in raw[i])
    for comp,q in pk:
        w=ALL^bitmask(comp)
        assert not apply_metric({(w,i):z for i,z in q},met,labels)
        assert all(offsets(comp)^s^sh[a]^cs==16 for i,_ in q for a,s,_ in raw[i])
        accumulate(comp,q)
    s=defaultdict(list)
    for (w,i),v in seed.items():
        s[w].append((i,v))
    for w,cols in s.items():
        accumulate(slots(ALL^w),cols)
    masks=sorted(req)
    asked=[[m,v] for m in masks for v in sorted(req[m])]
    ind={tuple(k):i for i,k in enumerate(asked)}
    _,_,_,_,plan=literal_source(cl,wire)
    forms=sorted({x[0] for x in plan})
    fx=[gxor(m,sh) for m in forms]
    tab=defaultdict(list)
    fs=[]
    for m,x in zip(forms,fx):
        fs.append(-1 if m&3 else len(tab[x]))
        if not m&3:
            tab[x].append(m)
    assert len(forms)==165 and max(fs)==6 and sum(map(len,tab.values()))==84
    old=base/"quartic-requests.bin"
    assert digest(old)==meta["quartic_requests_sha256"]
    old_bytes=old.read_bytes()
    n0,_,nt,nk,np0=struct.unpack_from("<5I",old_bytes,8)
    out=(b"FKH26S02"+struct.pack("<5I",len(masks),len(asked),nt,nk,np0)
         +np.asarray(masks,dtype="<u4").tobytes()
         +np.asarray([[ind.get((m,i),-1) for i in range(352)] for m in masks],dtype="<i4").tobytes()
         +old_bytes[28+353*4*n0:]+np.asarray(fs+fx,dtype="<i4").tobytes())
    o.mkdir(parents=True,exist_ok=True)
    f=o/"symbols.bin"
    f.write_bytes(out)
    rec=dict(schema="11d-H26-metric-zero-form-spinor-stage-v1",target_sha256=digest(required),
             metric_seed_sha256=digest(metric),source_symbol_fixture_sha256=digest(old),
             input_sha256=digest(f),coordinate_factors={"form":-2,"spinor":95040},
             masks={k:sum(m.bit_count()==k for m in masks) for k in (3,4)},
             request_count=len(asked),requests=asked,packets=pk,
             distribution=sorted(Counter(sum(d>=16 for d in c) for c,_ in pk).items()),
             ordered_transverse_forms_by_xor=tab)
    (o/"stage.json").write_text(json.dumps(rec,sort_keys=True,separators=(",",":"))+"\n")
    print("Staged",len(pk),"metric-zero packets,",len(asked),"raw slots,",len(masks),"masks",flush=True)


def readout(root,d,o):
    _,raw,met,labels,sh,cs,_=normalized_inputs(root)
    required,metric,ward=fixtures(d)
    rec=json.loads((o/"stage.json").read_bytes())
    assert rec["input_sha256"]==digest(o/"symbols.bin")
    assert rec["metric_seed_sha256"]==digest(metric) and rec["target_sha256"]==digest(required)
    binary=o/"symbols.i64"
    assert digest(binary)==(o/"cuda.SHA256SUMS").read_text().split()[0]
    vals=np.fromfile(binary,dtype="<i8").reshape(rec["request_count"],11)
    order={tuple(k):v.tolist() for k,v in zip(rec["requests"],vals)}
    ref=json.loads((o/"independent-symbol-replay.json").read_bytes())
    assert ref["different_cells"]==0 and ref["cells"]==vals.size
    t=json.loads(required.read_bytes())
    targetf=[tuple(x) for x in t["complete_transverse_coordinates_in_raw_A3_XOR_sector"]]
    rankf={x:i for i,x in enumerate(targetf)}
    assert len(rankf)==2940 and t["raw_A3_XOR_sector"]==(cs^16)
    b=json.loads(ward.read_bytes())
    assert digest(ward)==t["first_gravity_targets_sha256"]
    spin_target={k[1:]:95040*z for k,z in dec(b["real"]["v30"]).items()}
    assert len(spin_target)==1080
    targets=sorted(spin_target)+targetf
    idf={x:i for i,x in enumerate(targets)}
    assert len(idf)==len(targets)==4020
    forms={int(x):v for x,v in rec["ordered_transverse_forms_by_xor"].items()}

    def image(comp,cols):
        out={}
        c=bitmask(comp)
        for n in (3,4):
            for r in eligible(comp,n):
                m=c^r
                w=ALL^r
                sig=(-1)**sum(j>k for j in slots(r) for k in slots(m))
                off=offsets(slots(m))
                for i,x in cols:
                    for v,s,z in raw[i]:
                        y=order[m,32*v+s]
                        u=off^s^sh[v]
                        pre=sig*x*z
                        if n==3:
                            for fo,coef in zip(forms.get(u,()),y):
                                if coef:
                                    add(out,idf[w,fo],pre*coef)
                            assert not any(y[len(forms.get(u,())):])
                        else:
                            for a,coef in enumerate(y):
                                if coef:
                                    # Project n-gradient using e^0 -> -e^1.
                                    coord=(w,a or 1,u^cs^sh[a])
                                    if a<2:
                                        add(out,coord,pre*coef*(-1 if a==0 else 1))
                                    else:
                                        add(out,idf[coord],pre*coef)
        assert all(isinstance(k,int) for k in out) # all longitudinal entries cancel
        return out

    want={idf[k]:x for k,x in (spin_target|dec(t["required_H26_sharp_A29"])).items()}
    return binary,rec,met,labels,metric,b,targets,want,image


def assemble(root,d,o):
    binary,rec,met,labels,metric,b,targets,want,image=readout(root,d,o)

    mr=json.loads(metric.read_bytes())
    seed=dec(mr["H26_imag"])
    assert apply_metric(seed,met,labels)=={k[1:]:z for k,z in dec(b["imag"]["h27"]).items()}
    grouped=defaultdict(list)
    for (w,i),x in seed.items():
        grouped[w].append((i,x))
    rhs=dict(want)
    for w,col in grouped.items():
        for k,z in image(slots(ALL^w),col).items():
            add(rhs,k,-z)
    fd=o/"exact-rhs.json"
    fd.write_text(json.dumps(enc({(k,):z for k,z in rhs.items()}),separators=(",",":"))+"\n")
    div=[]
    rows=[]
    coefficients=[]
    offsets0=[0]
    nonzero=0
    for comp,q in rec["packets"]:
        out=image(comp,q)
        fac=gcd(*out.values()) or 1
        div.append(fac)
        nonzero+=bool(out)
        for k,v in sorted(out.items()):
            rows.append(k)
            coefficients.append(v//fac)
        offsets0.append(len(rows))
    idx=np.asarray(rows,dtype="<u2")
    data=np.asarray(coefficients,dtype="<i8")
    assert max(map(abs,coefficients))<2**63
    starts=np.asarray(offsets0,dtype="<u4")
    np.savez_compressed(o/"exact-source-column-csc.npz",data=data,rows=idx,starts=starts,divisors=div)
    for p in (257,509):
        dest=np.zeros((len(div)+1,len(targets)),dtype="<u2")
        for i,(a,b) in enumerate(zip(starts[:-1],starts[1:])):
            dest[i,idx[a:b]]=data[a:b]%p
        for k,q in rhs.items():
            dest[-1,k]=q.numerator*pow(q.denominator,-1,p)%p
        dest.tofile(o/f"coupled-aug-{p}.u16c")
    summary=dict(schema="11d-H26-second-order-augmented-exact-matrix-v1",nrows=len(targets),
                 nsource=len(div),nonzero_source_columns=nonzero,nnz=len(data),targets=targets,
                 rows_exact_nonzero_rhs=len(rhs),exact_rhs_sha256=digest(fd),
                 exact_sparse_bytes_sha256=digest(o/"exact-source-column-csc.npz"),
                 source_sha256=digest(o/"stage.json"),gpu_bank_sha256=digest(binary),
                 scope="Only the stated metric-zero sampled directions, appended to the frame-only metric lift. A deficient rank does not exclude the full frame+scale space.")
    (o/"matrix.json").write_text(json.dumps(summary,sort_keys=True,separators=(",",":"))+"\n")
    print("Coupled matrix:",len(targets),"rows,",len(div),"columns,",len(data),"exact nonzeros",flush=True)


def check_expanded(root,d,o):
    binary,rec,met,labels,metric,b,targets,want,image=readout(root,d,o)
    f=o/"explicit-S1-for-t2-curvature.json.gz"
    witness=json.loads(gzip.decompress(f.read_bytes()))
    assert witness["coefficient_matrix_sha256"]==digest(o/"exact-source-column-csc.npz")
    den=int(witness["H26_imag_shared_denominator_hex"],16)
    expanded={}
    grouped=defaultdict(list)
    for w,j,s in witness["H26_imag"]:
        z=int(s,16)
        assert (w,j) not in expanded and w.bit_count()==26
        expanded[w,j]=Q(z,den)
        grouped[w].append((j,z))
    got={}
    for w,col in grouped.items():
        for k,z in image(slots(ALL^w),col).items():
            add(got,k,z)
    assert {k:Q(x,den) for k,x in got.items()}==want
    assert apply_metric(expanded,met,labels)=={k[1:]:v for k,v in dec(b["imag"]["h27"]).items()}
    assert apply_metric(dec(witness["H28_real"]),met,labels)=={k[1:]:v for k,v in dec(b["real"]["h29"]).items()}
    # The real order-one H28 contributes only imaginary v_32 and A_31.
    # Under boost 3 these have no actual quotient coordinates, by the
    # same upper bound as the preceding explicit first-order replay.
    result=dict(schema="11d-high-frame-explicit-t2-curvature-raw-source-replay-v1",
                expanded_S1_sha256=digest(f),gpu_mixed_bank_sha256=digest(binary),
                expanded_H26_terms=len(expanded),checked_spinor_and_three_form_rows=len(targets),
                checked_nonzero_metric_rows=(len(b["imag"]["h27"])+len(b["real"]["h29"])),
                direct_exact_h_v_A_source_readout_matches_target=True,
                column_solve_not_used_in_readout=True,
                scope="This checks the expanded S1 used in the t^2 curvature equations, not an S2 for uncurled t^2.")
    (o/"explicit-S1-raw-source-replay.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print("Direct expanded S1 replay passes all",len(targets),"spinor and three-form rows.",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--cap",type=int,default=7500)
    g=p.add_mutually_exclusive_group()
    g.add_argument("--assemble",action="store_true")
    g.add_argument("--check-witness",action="store_true")
    a=p.parse_args()
    if a.assemble:
        assemble(a.root,a.directory,a.out)
    elif a.check_witness:
        check_expanded(a.root,a.directory,a.out)
    else:
        stage(a.root,a.directory,a.out,a.cap)


if __name__=="__main__":
    main()
