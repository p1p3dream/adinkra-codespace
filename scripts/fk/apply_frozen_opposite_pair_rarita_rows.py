#!/usr/bin/env python3
"""Apply the literal strict Rarita curl to compact complementary-pair sources."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

import check_frozen_Maxwell_metric_cleared_top as oracle
from apply_frozen_opposite_pair_fourform_rows import adjoint, scalar_pullback
from apply_frozen_opposite_pair_metric_rows import apply_row, source_bands
from check_frozen_pair_fourform_canary import field_matmul, residues, transform_bank
from check_frozen_pair_metric_residual import FIELDS, METRIC_PIN, MOM, setup
from seal_corrected_77_vertex_parity import t_gamma, w_metric
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def strict_covectors(cl, inv, vd, labels):
    """Return 540 times the strict readout before the Cartesian D transform."""
    gamma=cl["gamma_columns"]
    trace=lambda x:t_gamma(gamma,x)
    wt=lambda x:w_metric(gamma,trace(x))
    forms=tuple(sum(1<<j for j in t) for t in combinations(range(11),3))
    ext=np.array([np.outer(vd[a],inv[s]).reshape(-1) for a,s in labels])
    assert not np.any(ext.reshape(-1,11,32).transpose(0,2,1)@MOM)
    bank=np.zeros((len(labels),len(forms),32),dtype=np.complex128)
    checks=0
    for k,f in enumerate(forms):
        for d,(b,c) in enumerate(cl["C_inverse_columns"]):
            base=trace(trace({(f,b):c}))
            ins=wt(base)
            x=np.zeros(352,dtype=np.int64)
            for (m,h),v in base.items():
                x[32*(m.bit_length()-1)+h]-=15*v
            for (m,h),v in ins.items():
                x[32*(m.bit_length()-1)+h]+=v
            p={(1<<a,s):int(x[32*a+s]) for a in range(11) for s in range(32) if x[32*a+s]}
            q=wt(p)
            assert all(72*p.get(u,0)+18*q.get(u,0)==-1080*base.get(u,0)
                       for u in set(p)|set(q)|set(base))
            bank[:,k,d]=ext@x
            checks+=1
    return forms, bank, checks


def select(fixture, data, sector, grades):
    sw,_,_,_,S,V,H=action_basis(fixture)
    sd=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    vd=V.conj().T/np.sum(np.abs(V)**2,axis=0).round()[:,None]
    vd*=np.array([-1]+[1]*10)[None,:]
    assert np.array_equal(vd@MOM,np.eye(11)[:,1])
    rows=[]
    for k,t in sorted(data["sections"][sector]["bands"].items(),key=lambda z:int(z[0])):
        r=int(k)
        if grades and r not in grades:
            continue
        packet=t.get("rarita_full_vector_spinor")
        if packet is None:
            continue
        for x in packet["literal_separating_rows"]:
            m=x["PBW_Weyl_mask"]
            b,a,s=x["external_Cartan_label"]
            assert b==1 and a not in (1,2) and sw[s][0]==1 and m.bit_count()==r
            rows.append((m,(a,s)))
    if grades:
        assert set(grades)=={m.bit_count() for m,_ in rows}
    else:
        assert len(rows)==(36 if sector=="Einstein" else 96)
    return S,sd,vd,H[1:].reshape(320,320),rows


def run(clifford,metric,plan,readout,sector,inputs,out,device_inputs=(),grades=()):
    c,m,t=(k.read_bytes() for k in (clifford,metric,readout))
    assert sha256(c).hexdigest()==GAMMA_PIN and sha256(m).hexdigest()==METRIC_PIN
    assert sha256(plan.read_bytes()).hexdigest()==oracle.PLAN_SHA
    cl=json.loads(c)
    S,sd,vd,H,rows=select(cl,json.loads(t),sector,grades)
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,x) in enumerate(cl["C_inverse_columns"]):
        charge[i,j]=-x
    _,_,_,B,_,_=setup(cl,json.loads(m))
    B=B/2
    Br=1j*np.einsum("a,aij->ij",MOM,charge@gamma_matrices(cl))/2
    assert np.array_equal(S.T@Br@S,B)
    labs=sorted(set(v for _,v in rows))
    index={v:q for q,v in enumerate(labs)}
    forms,W,checked=strict_covectors(cl,sd,vd,labs)
    columns=source_bands(sector,inputs,device_inputs)
    addr={(r,k):{tuple(x):i for i,x in enumerate(l)} for r,k,l,*_ in columns}
    count=sum(q[4] for q in columns)
    out.mkdir(exist_ok=False,parents=True)
    results={}
    for p,i in FIELDS.items():
        if any(str(p) not in c[3] for c in columns):
            continue
        oracle.P,oracle.I,oracle.P2_INV=p,i,pow(2,-1,p)
        br,mom,change,h,b=(residues(z,p,i) for z in (Br,MOM,sd,H,B))
        pull,forward_controls,transpose_controls=adjoint(b,p)
        # Each raw operator is D_j on a literal scalar A3 component.
        weights=field_matmul(residues(W,p,i),change.T,p)
        assert all(pow(540,-1,p)*540%p==1 for _ in range(1))
        weights=weights*pow(540,-1,p)%p
        requests=defaultdict(list)
        wanted={r for r,k in addr if k=="H"}
        scalar={r for r,k in addr if k=="scale"}
        for row,(word,lab) in enumerate(rows):
            for k,form in enumerate(forms):
                v=defaultdict(int)
                for j in np.flatnonzero(weights[index[lab],k]):
                    for pre,z in pull(word,(int(j),)):
                        g=pre.bit_count()
                        if any(abs(k-g) in (1,3) for k in wanted) or any(abs(k-g) in (0,2) for k in scalar):
                            v[pre]+=z*int(weights[index[lab],k,j])
                requests[form].extend((row,pre,z%p) for pre,z in v.items() if z%p)

        all_ops=oracle.TRI+tuple((j,) for j in range(32))
        # Cache only form-independent word paths, with a bounded entry count.
        @lru_cache(maxsize=128)
        def frame_paths(word):
            by={}
            addresses={}
            for j,ops in enumerate(all_ops):
                for pre,z in pull(word,ops):
                    r=pre.bit_count()
                    if r not in wanted:
                        continue
                    if pre not in addresses:
                        coords=addr[r,"H"]
                        addresses[pre]=[(a,x) for a in range(320) if (x:=coords.get((pre,a))) is not None]
                    for a,x in addresses[pre]:
                        by.setdefault(r,[]).append((a,j,x,z))
            return {r:tuple(np.array(v,dtype=np.int64).T) for r,v in by.items()}

        regs=[defaultdict(lambda:defaultdict(int)) for _ in rows]
        nforms=0; form_words=0
        for form, req in requests.items():
            if not req:
                continue
            C,L,Z=oracle.make_bank(cl,plan,form,br,mom)
            X,Y=transform_bank(C,L,change,h,p,return_arrays=True)
            bank=np.column_stack((X,Y))
            sz=field_matmul(field_matmul(change,Z,p),change.T,p)
            @lru_cache(None)
            def form_row(word):
                ret={}
                for r,(a,j,k,z) in frame_paths(word).items():
                    select=bank[a,j]*z%p
                    v=defaultdict(int)
                    for x,y in zip(k,select,strict=True):
                        if y:v[int(x)]+=int(y)
                    if v:ret[r,"H"]=v
                if scalar:
                    for w,v in scalar_pullback(word,sz,b,p).items():
                        r=w.bit_count()
                        if r in scalar and (k:=addr[r,"scale"].get((w,0))) is not None:
                            ret.setdefault((r,"scale"),{})[k]=v
                return ret
            for row,word,w in req:
                for band,rr in form_row(word).items():
                    dest=regs[row][band]
                    for j,v in rr.items():
                        dest[j]+=w*v
            nforms+=1
            form_words+=form_row.cache_info().currsize
        outrows=[]
        for rr in regs:
            off=0
            r={}
            for g,k,_,fields,n,*_ in columns:
                r.update((off+j,v) for j,v in apply_row(rr.get((g,k),{}),fields[str(p)],n,p))
                off+=n
            assert off==count
            outrows.append(r)
        wire=json.dumps(outrows,separators=(",",":")).encode()+b"\n"
        (out/f"rows-{p}.json").write_bytes(wire)
        rank=solve(outrows,count,p)["rank"]
        results[str(p)]={"columns":count,"rank":rank,"matrix_sha256":sha256(wire).hexdigest(),
                         "raw_threeform_components_used":nforms,"form_word_pairs":form_words,
                         "forward_PBW_controls":forward_controls,"transpose_pairing_controls":transpose_controls}
        print(sector,p,count,len(rows),rank,nforms,form_words,flush=True)
    assert results
    receipt={"schema":"11d-frozen-opposite-pair-literal-strict-Rarita-rows-v1",
             "sector":sector,"plan_sha256":oracle.PLAN_SHA,"readout_sha256":sha256(t).hexdigest(),
             "source_bands":[(a,b) for a,b,*_ in columns],"source_hashes":[q[-2:] for q in columns],
             "strict_formula":"(-15I+WT)T^2 C^-1 D A / 540",
             "strict_trace_inverse_entries_checked":checked,
             "rows":[(x,(1,*v)) for x,v in rows],"fields":results,
             "literal_potential_kept_before_D":True,
             "complete_selected_Rarita_row_set":not grades,"full_source_membership_claim":False}
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","metric","plan","readout","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--sector",choices=("Einstein","Rarita"),required=True)
    p.add_argument("--input",type=Path,action="append",default=[])
    p.add_argument("--gpu-input",type=Path,nargs=2,action="append",default=[])
    p.add_argument("--rarita-grades",type=int,nargs="+",default=())
    a=p.parse_args()
    assert a.input or a.gpu_input
    run(a.clifford,a.metric,a.plan,a.readout,a.sector,a.input,a.out,a.gpu_input,a.rarita_grades)
