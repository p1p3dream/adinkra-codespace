#!/usr/bin/env python3
"""Apply selected literal four-form coordinates by transposing the PBW action."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np

import check_frozen_Maxwell_metric_cleared_top as oracle
from apply_frozen_opposite_pair_metric_rows import apply_row, source_bands
from check_frozen_pair_fourform_canary import action, field_matmul, residues, transform_bank
from check_frozen_pair_metric_residual import FIELDS, METRIC_PIN, MOM, setup
from evaluate_frozen_Maxwell_top_metric import wedge_sign
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def selected_rows(sector, t, V):
    d=V.conj().T / np.sum(np.abs(V)**2,axis=0).round()[:,None]
    d*=np.array([-1]+[1]*10)[None,:]  # the literal A3 bank has lower indices
    assert np.array_equal(d@MOM,np.eye(11)[:,1])
    cart=tuple(combinations(range(11),3))
    rows=[]
    for r, band in sorted(t["sectors"][sector]["bands"].items(),key=lambda z:int(z[0])):
        for item in band["literal_rows_on_highest_fibre_contraction"]:
            a,*b=item["fourform_Cartan_indices"]
            m=item["PBW_Weyl_mask"]
            assert a==1 and 1 not in b and m.bit_count()==int(r)
            pairs=[]
            for c in cart:
                q=d[np.ix_(b,c)]
                v=sum((-1)**sum(s[i]>s[j] for i,j in combinations(range(3),2))*
                      q[0,s[0]]*q[1,s[1]]*q[2,s[2]] for s in permutations(range(3)))
                if v:
                    # No components with a longitudinal Cartesian leg are
                    # sampled.  This is G=p^A, not the later Rarita readout.
                    assert not set(c)&{1,2}
                    pairs.append((c,v))
            rows.append((m,tuple(b),pairs))
    assert len(rows)==(17 if sector=="Einstein" else 42)
    return rows


def adjoint(B,p):
    # The transpose of left creation is contraction at the same position;
    # the transpose of half-bracket contraction creates at its other index.
    b=tuple(tuple((int(j),int(B[d,j])) for j in np.flatnonzero(B[d])) for d in range(32))
    def one(word,d,n,u):
        if word&(1<<d):
            u[word^(1<<d)]+=n*wedge_sign(d,word)
        for j,v in b[d]:
            if not (word&(1<<j)):
                u[word|(1<<j)]+=n*v*wedge_sign(j,word)
    def apply(m,ops):
        r={m:1}
        for d in ops:
            u=defaultdict(int)
            for w,n in r.items():
                one(w,d,n,u)
            r=u
        if len(ops)==3:
            a,b,c=ops
            for d,n in ((c,-B[a,b]),(b,B[a,c]),(a,-B[b,c])):
                if n:one(m,d,int(n),r)
        return tuple((w,n%p) for w,n in sorted(r.items()) if n%p)
    forward,n=action(B,p)
    tests=0
    for j in range(48):
        m=((1<<(18+j%14))-1)^(1<<(j*7%32))
        a=j%29
        op=(a,) if j%2 else (a,a+1,a+3)
        for w,v in forward(m,op):
            assert dict(apply(w,op))[m]==v
            tests+=1
    assert tests
    return apply,n,tests


def scalar_pullback(m,Z,B,p):
    # Physical scalar convention is already present in make_bank. A raw
    # ordered quadratic equals its exterior wedge plus the half bracket.
    S=defaultdict(int)
    const=int((Z*B).sum())%p
    S[m]=const
    for a,b in combinations(range(32),2):
        t=int((Z[a,b]-Z[b,a])%p)
        if not t:
            continue
        va={m:1}
        for d in (a,b):
            u=defaultdict(int)
            for w,n in va.items():
                if w&(1<<d):
                    u[w^(1<<d)]+=n*wedge_sign(d,w)
                for j in np.flatnonzero(B[d]):
                    if not w&(1<<int(j)):
                        u[w|(1<<int(j))]+=int(B[d,j])*n*wedge_sign(int(j),w)
            va=u
        # The antisymmetric wedge is D_a D_b minus its half bracket.
        S[m]-=t*int(B[a,b])
        for w,n in va.items():
            S[w]+=n*t
    return {w:n%p for w,n in S.items() if n%p}


def run(clifford,metric,plan,readout,sector,inputs,out,device_inputs=()):
    c,m,t=(k.read_bytes() for k in (clifford,metric,readout))
    assert sha256(c).hexdigest()==GAMMA_PIN and sha256(m).hexdigest()==METRIC_PIN
    cl=json.loads(c)
    _,_,_,_,S,V,H=action_basis(cl)
    inv=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,x) in enumerate(cl["C_inverse_columns"]):
        charge[i,j]=-x
    _,_,_,B,_,_=setup(cl,json.loads(m))
    B=B/2
    Br=1j*np.einsum("a,aij->ij",MOM,charge@gamma_matrices(cl))/2
    assert np.array_equal(S.T@Br@S,B)
    row_info=selected_rows(sector,json.loads(t),V)
    columns=source_bands(sector,inputs,device_inputs)
    addr={(r,k):{tuple(x):i for i,x in enumerate(l)} for r,k,l,*_ in columns}
    out.mkdir(exist_ok=False,parents=True)
    results={}
    for p,i in FIELDS.items():
        if any(str(p) not in c[3] for c in columns):
            continue
        oracle.P,oracle.I,oracle.P2_INV=p,i,pow(2,-1,p)
        br,mom,sd,h,b=(residues(z,p,i) for z in (Br,MOM,inv,H[1:].reshape(320,320),B))
        pull,prev,tests=adjoint(b,p)
        rr=[{} for _ in row_info]
        used=0
        by_form=defaultdict(list)
        for j,(word,label,pairs) in enumerate(row_info):
            r=word.bit_count()
            possible=[(g,k) for g,k,*_ in columns if
                      (k=="H" and abs(g-r) in (1,3)) or (k=="scale" and abs(g-r) in (0,2))]
            if possible:
                by_form[tuple(label)].append((j,word,pairs,possible))
        for items in by_form.values():
            pairs=items[0][2]
            assert all(pairs==a[2] for a in items)
            C=np.zeros((320,len(oracle.TRI)),dtype=np.int64)
            L=np.zeros((320,32),dtype=np.int64)
            Z=np.zeros((32,32),dtype=np.int64)
            for k,z in pairs:
                fac=int(residues(np.array([z]),p,i)[0])
                U=oracle.make_bank(cl,plan,sum(1<<v for v in k),br,mom)
                C+=fac*U[0]; L+=fac*U[1]; Z+=fac*U[2]
            cube,linear=transform_bank(C%p,L%p,sd,h,p,return_arrays=True)
            sz=field_matmul(field_matmul(sd,Z%p,p),sd.T,p)
            for j,word,_,possible in items:
                row_regs={(g,k):defaultdict(int) for g,k in possible}
                sm=scalar_pullback(word,sz,b,p)
                for m,z in sm.items():
                    g=m.bit_count()
                    if (g,"scale") in row_regs:
                        a=addr[g,"scale"].get((m,0))
                        if a is not None:row_regs[g,"scale"][a]+=z
                by_mask={}
                for bank,ops_set in ((cube,oracle.TRI),(linear,[(a,) for a in range(32)])):
                    for k,ops in enumerate(ops_set):
                        vv=bank[:,k]
                        nonzero=np.flatnonzero(vv)
                        if not len(nonzero):
                            continue
                        for m,z in pull(word,ops):
                            g=m.bit_count()
                            if (g,"H") not in row_regs:
                                continue
                            d=by_mask.get(m)
                            if d is None:
                                d=[(h0,idx) for h0 in range(320)
                                   if (idx:=addr[g,"H"].get((m,h0))) is not None]
                                by_mask[m]=d
                            for h0,idx in d:
                                if vv[h0]:
                                    row_regs[g,"H"][idx]+=z*int(vv[h0])
                offset=0
                for g,k,_,fields,n,*_ in columns:
                    if (g,k) in row_regs:
                        rr[j].update((offset+ix,v) for ix,v in
                                     apply_row(row_regs[g,k],fields[str(p)],n,p))
                    offset+=n
                assert offset==sum(q[4] for q in columns)
                used+=1
        rank=solve(rr,offset,p)["rank"]
        wire=json.dumps(rr,separators=(",",":")).encode()+b"\n"
        (out/f"rows-{p}.json").write_bytes(wire)
        results[str(p)]={"matrix_sha256":sha256(wire).hexdigest(),"rank":rank,
                        "columns":offset,"reachable_output_PBW_rows":used,
                        "forward_PBW_controls":prev,"transpose_pairing_controls":tests}
        print(sector,p,offset,len(rr),rank,flush=True)
    assert results
    (out/"receipt.json").write_text(json.dumps({
        "schema":"11d-frozen-opposite-pair-literal-fourform-separating-rows-v1",
        "sector":sector,"plan_sha256":oracle.PLAN_SHA,"readout_sha256":sha256(t).hexdigest(),
        "source_bands":[(a,b) for a,b,*_ in columns],"source_hashes":[q[-2:] for q in columns],
        "rows":[(x,(1,*b)) for x,b,_ in row_info],"fields":results,
        "both_Rarita_and_metric_included":False,"full_source_membership_claim":False},
        indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","metric","plan","readout","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--sector",choices=("Einstein","Rarita"),required=True)
    p.add_argument("--input",type=Path,action="append",default=[])
    p.add_argument("--gpu-input",type=Path,nargs=2,action="append",default=[])
    a=p.parse_args()
    assert a.input or a.gpu_input
    run(a.clifford,a.metric,a.plan,a.readout,a.sector,a.input,a.out,a.gpu_input)
