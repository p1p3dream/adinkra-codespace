#!/usr/bin/env python3
"""Exact raw coefficient pilot on the next boosted frame block."""

import argparse
import struct
import json
from verify_descendant_prolongation_certificate import sha
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from solve_descendant_prolongations import add,axpy,echelon,kernel_maps


def exact_raw_metric_columns(cl,metric):
    """Relabel fundamental fixture columns and cross-check against literal Eq.25."""
    gam=cl["gamma_columns"]
    inv=cl["C_inverse_columns"]
    C={t:(s,c) for s,(t,c) in enumerate(inv)}
    idx={tuple(p):j for j,p in enumerate(metric["h_component_labels"])}
    for v in range(1,11):
        for s,(t,q) in enumerate(inv):
            transported={(d,j):Q(q*i,b) for d,j,(a,_,i,b) in
                         metric["typed_H_columns"][(v-1)*32+t] if i and not a}
            f,c=gam[v][t]
            g,z=gam[0][f]
            u,w=C[g]
            expected={}
            for vec,h,fac in ((v,s,1),(0,u,-q*c*z*w)):
                fund,coeff=inv[h]
                for a in range(11):
                    d,sign=gam[a][fund]
                    p=tuple(sorted((vec,a)))
                    value=Q(fac*sign*coeff*(-1 if vec==0 else 1)
                            *(-1 if a==0 else 1)*(2 if vec==a else 1),16)
                    add(expected,(d,idx[p]),value)
            assert transported==expected,(v,s)
            yield transported


def isolate_scale(rows,labels,scale_column):
    """Add the exact trace equation and strip its isolated column."""
    trace={}
    for j,(a,b) in enumerate(labels):
        if a==b:
            axpy(trace,rows[j],-1 if a==0 else 1)
    assert trace == {scale_column:-22},trace
    return [{k:c for k,c in r.items() if k!=scale_column} for r in rows] + [trace]


def load_rows(root, derivatives=16, frame_weight=-1):
    assert derivatives in (16,32) and frame_weight in (-1,1)
    P=root
    files = {
        "gamma":P/"physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json",
        "null":P/"physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "hooks":P/"physical-dual-typed-first-local-gauge-20261119/hook-full-operands.bin",
        "metric":P/"physical-fk-pure-primitive-source-20261119/null-metric-clifford-fixture.json",
    }

    G=json.loads(files['gamma'].read_bytes())
    gam=G['gamma_columns']
    boost=[gam[1][s][1]*gam[0][gam[1][s][0]][1] for s in range(32)]
    cl=json.loads(files['null'].read_bytes())
    assert gam == cl["gamma_columns"]
    assert all(c==2*int(a==b and a<16)
               for a,row in enumerate(cl["D_bracket_imaginary_coefficients"])
               for b,c in enumerate(row))
    c_inv=cl['C_inverse_columns']
    c = {t:(s,x) for s,(t,x) in enumerate(c_inv)}
    space={}
    labels=[]
    for v in range(2,11):
        for s in range(32):
            if boost[s]!=-frame_weight: continue
            k,x=c_inv[s]
            m,y=gam[v][k]
            n,z=gam[0][m]
            t,l=c[n]
            assert boost[t]==frame_weight
            fac=-x*y*z*l
            j=len(labels); labels.append((v,s,t,fac))
            space.setdefault((v-1)*32+s,[]).append((j,2))
            space.setdefault(t,[]).append((j,-frame_weight*fac))
    assert len(labels)==144
    raw=files['hooks'].read_bytes()
    assert raw[:8]==b'FKGRDV01'
    nx,ny,v,spin,h,words,ne,npbw=struct.unpack_from('<8I',raw,8)
    assert (nx,ny,v,spin,h,words)==(605,5082,11,32,320,507)
    hook_receipt = (P/"physical-dual-typed-first-local-gauge-20261119"
                      /"dual-typed-first-local-kernel-receipt.json")
    assert json.loads(hook_receipt.read_bytes())["full_device_input_sha256"]==sha(files["hooks"])
    size=(nx+ny)*spin+1
    csr=np.frombuffer(raw,dtype='<u4',count=size,offset=40)
    items=np.frombuffer(raw,dtype='<i4',count=2*ne,offset=40+4*size).reshape(-1,2)
    rows=[{} for _ in range(nx+ny)]
    N=144
    for i in range(len(rows)):
        for d in range(derivatives):
            u=32*i+d
            for h,a in items[csr[u]:csr[u+1]]:
                for s,m in space.get(h,()):
                    add(rows[i],N*d+s,int(a)*m)
    metric=json.loads(files['metric'].read_bytes())
    metric_columns=list(exact_raw_metric_columns(cl,metric))
    assert len(metric_columns)==320
    mr=[{} for _ in range(66)]
    for h,t in space.items():
        # Metric columns start from a unit fundamental frame coordinate and
        # apply C internally. The hook bundle instead uses a unit raw lower
        # coordinate. Map the free H slot only; D already has the raw label.
        for (d,j),coeff in metric_columns[h].items():
            if d<derivatives:
                for s,m in t:
                    add(mr[j],N*d+s,coeff*m)
    # All H metric coefficients are purely imaginary. Identify one scale
    # variable with (1/i) times the actual scale to strip that common phase.
    for j,(a,b) in enumerate(metric["h_component_labels"]):
        if a==b and frame_weight==-1:
            add(mr[j],derivatives*N,2 if a==0 else -2)
    return files, labels, rows, mr


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",type=Path)
    parser.add_argument("output",type=Path)
    opts=parser.parse_args()
    files, labels, hooks, metric = load_rows(opts.results)
    N=len(labels)
    p=echelon(hooks)
    hook_rank=len(p)
    free,ker=kernel_maps(p,16*N)
    hook_isolated=sum(any(not ker[d*N+s] for d in range(16)) for s in range(N))
    rows=hooks+metric
    p=echelon(rows)
    joint_rank=len(p)
    free,ker=kernel_maps(p,16*N+1)
    joint_isolated=sum(any(not ker[d*N+s] for d in range(16)) for s in range(N))
    out={
        "schema":"11d-frozen-null-next-frame-hook-raw-pilot-v1",
        "input_sha256":{k:sha(v) for k,v in files.items()},
        "frame_registers":N,"derivative_frame_cells":16*N,
        "extra_scale_cells":1,"hook_rank_Q":hook_rank,"joint_rank_Q":joint_rank,
        "raw_joint_kernel_dimension":len(free),
        "frame_entries_isolated_by_a_single_derivative":{"hook":hook_isolated,"joint":joint_isolated},
        "scope":"Unconstrained derivative registers on the next boost block. This is not a physical or active-Clifford solution count.",
    }
    opts.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
