#!/usr/bin/env python3
"""Apply the literal strict Rarita curl to compact complementary-pair sources."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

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


def run(clifford,metric,plan,readout,sector,inputs,out,device_inputs=(),grades=(),
        cuda_ext=None,cuda_literal=False,cuda_controls=0,cuda_pullback=False,cuda_project=False):
    start=perf_counter()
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
    addr={} if cuda_pullback else {(r,k):{tuple(x):i for i,x in enumerate(l)} for r,k,l,*_ in columns}
    wanted={r for r,k,*_ in columns if k=="H"}
    scalar={r for r,k,*_ in columns if k=="scale"}
    count=sum(q[4] for q in columns)
    out.mkdir(exist_ok=False,parents=True)
    results={}
    clocks={}
    for p,i in FIELDS.items():
        if any(str(p) not in c[3] for c in columns):
            continue
        oracle.P,oracle.I,oracle.P2_INV=p,i,pow(2,-1,p)
        br,mom,change,h,b=(residues(z,p,i) for z in (Br,MOM,sd,H,B))
        pull,forward_controls,transpose_controls=adjoint(b,p)
        # Each raw operator is D_j on a literal scalar A3 component.
        weights=field_matmul(residues(W,p,i),change.T,p)
        weights=weights*pow(540,-1,p)%p
        requests=defaultdict(list)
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
        @lru_cache(maxsize=1024)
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
        device=None
        t1=perf_counter()
        if cuda_ext:
            from frozen_strict_curvature_cuda import ExteriorCUDA
            device=ExteriorCUDA(cuda_ext,h,change,np.array(oracle.TRI,dtype=np.int32),p)
            if cuda_literal:
                device.load_plan(plan,cl,br,mom,i)
            if cuda_pullback:
                device.load_pullback(b,columns,requests,len(rows))
            if cuda_project:
                device.load_projection(columns)
        clock=dict(device_setup_seconds=perf_counter()-t1,literal_bank_seconds=0.,
                   exterior_transform_seconds=0.,sparse_pullback_seconds=0.)
        clocks[str(p)]=clock
        for form, req in requests.items():
            if not req:
                continue
            t0=perf_counter()
            if cuda_pullback:
                bank,Z=device.pull_form(form,nforms<cuda_controls)
                if bank is not None:
                    C,L,Z0=oracle.make_bank(cl,plan,form,br,mom)
                    X,Y=transform_bank(C,L,change,h,p,return_arrays=True)
                    assert np.array_equal(Z,Z0) and np.array_equal(bank[:,:4960],X)
                    assert np.array_equal(bank[:,4960:],Y)
                nforms+=1
                form_words+=len({w for _,w,_ in req})
                clock["device_form_and_pull_wall_seconds"]=clock.get("device_form_and_pull_wall_seconds",0)+perf_counter()-t0
                if nforms%25==0:
                    print(sector,p,"strict CUDA pullback",nforms,"word pairs",form_words,flush=True)
                continue
            if cuda_literal:
                t1=t0
                bank,Z=device.form(form)
                if nforms<cuda_controls:
                    C,L,Z0=oracle.make_bank(cl,plan,form,br,mom)
                    X,Y=transform_bank(C,L,change,h,p,return_arrays=True)
                    assert np.array_equal(Z,Z0) and np.array_equal(bank[:,:4960],X)
                    assert np.array_equal(bank[:,4960:],Y)
            else:
                C,L,Z=oracle.make_bank(cl,plan,form,br,mom)
                t1=perf_counter()
                if device is None:
                    X,Y=transform_bank(C,L,change,h,p,return_arrays=True)
                    bank=np.column_stack((X,Y))
                else:
                    bank=device(C,L)
            sz=field_matmul(field_matmul(change,Z,p),change.T,p)
            t2=perf_counter()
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
            clock["literal_bank_seconds"]+=t1-t0
            clock["exterior_transform_seconds"]+=t2-t1
            clock["sparse_pullback_seconds"]+=perf_counter()-t2
            if nforms%25==0:
                print(sector,p,"strict form progress",nforms,"word pairs",form_words,
                      "path cache",frame_paths.cache_info().currsize,flush=True)
        if device is not None:
            assert device.banks==nforms
            clock["exterior_CUDA_seconds"]=device.device_ms/1000
            if cuda_pullback:
                clock["sparse_pullback_CUDA_seconds"]=device.pullback_ms/1000
                clock["pullback_layout_sha256"]=device.pullback_layout_sha256
                clock["pullback_requests"]=device.pullback_nrequests
                clock["pullback_workspace_bytes"]=device.pullback_workspace_bytes
        clock["banks"]=nforms
        outrows=[]
        device_rank=None
        t0=perf_counter()
        if cuda_project:
            z,clock["source_basis_CUDA_seconds"],device_rank,clock["rank_CUDA_seconds"]=device.project()
            assert z.shape==(len(rows),count)
            clock["source_basis_bytes"]=device.projection_bytes
            outrows=[{int(j):int(a[j]) for j in np.flatnonzero(a)} for a in z]
        else:
            projected_rows=device.pulled_rows() if cuda_pullback else (
                [rr.get((g,k),{}) for g,k,*_ in columns] for rr in regs)
            for rr in projected_rows:
                off=0
                r={}
                for raw,(_,_,_,fields,n,*_) in zip(rr,columns,strict=True):
                    r.update((off+j,v) for j,v in apply_row(raw,fields[str(p)],n,p))
                    off+=n
                assert off==count
                outrows.append(r)
        clock["row_readback_and_basis_seconds"]=perf_counter()-t0
        if device is not None:
            device.close()
        wire=json.dumps(outrows,separators=(",",":")).encode()+b"\n"
        (out/f"rows-{p}.json").write_bytes(wire)
        rank=device_rank if device_rank is not None else solve(outrows,count,p)["rank"]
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
    time_receipt=dict(fields=clocks,worker_wall_seconds=perf_counter()-start,
                      device_literal_banks=cuda_literal,
                      device_sparse_pullback=cuda_pullback,
                      device_source_basis=cuda_project,
                      device_exact_rank=cuda_project,
                      complete_device_bank_controls_per_field=cuda_controls,
                      cuda_library_sha256=sha256(cuda_ext.read_bytes()).hexdigest() if cuda_ext else None)
    (out/"timing.json").write_text(json.dumps(time_receipt,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","metric","plan","readout","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--sector",choices=("Einstein","Rarita"),required=True)
    p.add_argument("--input",type=Path,action="append",default=[])
    p.add_argument("--gpu-input",type=Path,nargs=2,action="append",default=[])
    p.add_argument("--rarita-grades",type=int,nargs="+",default=())
    p.add_argument("--cuda-exterior",type=Path,
                   help="persistent strict curvature exterior transform .so")
    p.add_argument("--cuda-literal",action="store_true")
    p.add_argument("--cuda-controls",type=int,default=0,
                   help="cross-check this many complete fused banks against the CPU oracle per field")
    p.add_argument("--cuda-pullback",action="store_true",
                   help="keep frame and scale pullbacks on the same device as the fused banks")
    p.add_argument("--cuda-project",action="store_true",
                   help="project the accumulated rows onto the source basis on the same device")
    a=p.parse_args()
    assert a.input or a.gpu_input
    assert (not a.cuda_literal or a.cuda_exterior) and (not a.cuda_controls or a.cuda_literal) and a.cuda_controls>=0
    assert not a.cuda_pullback or a.cuda_literal
    assert not a.cuda_project or a.cuda_pullback
    run(a.clifford,a.metric,a.plan,a.readout,a.sector,a.input,a.out,a.gpu_input,a.rarita_grades,
        a.cuda_exterior,a.cuda_literal,a.cuda_controls,a.cuda_pullback,a.cuda_project)
