#!/usr/bin/env python3
"""Apply the frozen ordinary metric double curl to the pair stabilizer bases."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from evaluate_frozen_Maxwell_top_metric import SYM, SYM_ID, bit_labels, wedge_sign
from seal_frozen_universal_pair_kernels import solve
from solve_frozen_Maxwell_global_metric_bands import exact_metric_setup, matmul
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, operators


METRIC_PIN="760d6fe3deb4368cd95f29c51949181a722642dd4dea9db0715a18faba39162c"
FULL=(1<<32)-1
MOM=np.array([0,1,-1j,*([0]*8)],dtype=np.complex128)
FIELDS={257:16,509:208}


def chart(p):
    s=1
    labels=list(combinations_with_replacement([i for i in range(11) if i!=s],2))
    assert p[s]==1 and len(labels)==55
    R=np.zeros((66,55),dtype=np.complex128)
    for k,(a,b) in enumerate(labels):
        for m,n,x in ((a,b,1),(s,b,-p[a]),(s,a,-p[b]),(s,s,p[a]*p[b])):
            R[SYM_ID[tuple(sorted((m,n)))],k]+=x
    return R,labels


def setup(cl,metric):
    _,den,A,B=exact_metric_setup({"Clifford":cl,"literal_metric":metric})
    B=np.einsum("a,aij->ij",MOM,B)
    assert np.array_equal(B,B.T)
    _,_,_,_,roots=operators(cl)
    for _,S,_,_ in roots:
        assert not (S.T@B+B@S).any()
    R,labels=chart(MOM)
    # The metric plan has constant scale 16*den. The Weyl PBW contraction
    # supplies a further 1/2, so use the common scale 32*den.
    W=2*matmul(A.reshape(-1,66),R).reshape(32,320,55)
    C=matmul(B.T,W.reshape(32,-1)).reshape(32,320,55)/2
    assert all(np.array_equal(z,z.round()) for z in (C,W))
    return W,C,A,B,labels,32*den


def field(W, C, p, i):
    assert i*i%p==p-1
    def table(A):
        res=(A.real.astype(np.int64)+i*A.imag.astype(np.int64))%p
        return [[tuple((int(k),int(res[d,h,k])) for k in np.flatnonzero(res[d,h]))
                 for d in range(32)] for h in range(320)]
    return table(W),table(C)


def compose(mask,h,rows_w,rows_c):
    for d in bit_labels(FULL^mask):
        new=mask|(1<<d);s=wedge_sign(d,mask)
        for k,c in rows_w[h][d]:
            yield new,k,s*c
    for d in bit_labels(mask):
        new=mask^(1<<d);s=wedge_sign(d,mask)
        for k,c in rows_c[h][d]:
            yield new,k,s*c


def direct_control(A,B,W,C,labels):
    # Compute the R_{1a,1b} entries directly from the readout tensor,
    # postponing the double curl until after word insertion/contraction.
    n=0
    for k in range(12):
        h=(19*k+9)%320
        m=((1 << (13+k))-1) ^ (1<<((3*k+1)%32))
        for d in range(32):
            z=(2*A[d,h] if not m&(1<<d) else B[:,d]@A[:,h])*wedge_sign(d,m)
            t=lambda a,b:z[SYM_ID[tuple(sorted((a,b)))]]
            rr=[t(a,b)-MOM[a]*t(1,b)-MOM[b]*t(1,a)+MOM[a]*MOM[b]*t(1,1) for a,b in labels]
            assert np.array_equal(rr,(W if not m&(1<<d) else C)[d,h]*wedge_sign(d,m))
            n+=len(rr)
    return n


def run(stage,basis_path,cl_path,metric_path,out,only_fibre=None,only_PBW=None):
    def pinned(path,ref):
        b=path.read_bytes(); assert sha256(b).hexdigest()==ref, path
        return json.loads(b)
    cl=pinned(cl_path,GAMMA_PIN); metric=pinned(metric_path,METRIC_PIN)
    raw_stage=(stage/"manifest.json").read_bytes()
    pin=sha256(raw_stage).hexdigest(); m=json.loads(raw_stage)
    basis_raw=basis_path.read_bytes(); b=json.loads(basis_raw)
    opposite=m["schema"]=="11d-frozen-opposite-null-pair-polynomial-extension-stage-v1"
    if opposite:
        assert raw_stage==basis_raw and m["carrier"]=="frame"
    else:
        assert b["stage_sha256"]==pin and b["field_bases_cover_full_rational_dimension"]
    sector=m["sector"] if opposite else m["schema"].split("-")[2]
    assert sector in ("Einstein","Rarita")
    W,C,A,B,labels,den=setup(cl,metric)
    direct=direct_control(A,B,W,C,labels)
    all_inputs=[]
    for r,x in sorted(b["bands"].items(),key=lambda z:int(z[0])):
        if opposite:
            labels_raw=json.loads((stage/f"g{r}.labels.json").read_bytes())
            inp=labels_raw["word_frame_fibre_addresses"]
            assert len(inp)==x["columns"]
            all_inputs.append((int(r),inp,x["rank_results"]))
        else:
            labels_raw=json.loads((stage/f"g{r}-labels.json").read_bytes())
            inp=labels_raw[f"input_masks_frame_{'weyl' if sector=='Einstein' else 'rarita'}"]
            assert len(inp)==m["bands"][r]["columns"] and x["characteristic_zero_nullity_from_covariants"]==m["bands"][r]["required_kernel_dimension"]
            all_inputs.append((int(r),inp,x["fields"]))
    out.mkdir(exist_ok=False,parents=True)
    results={}
    for p,i in FIELDS.items():
        w,c=field(W,C,p,i)
        @lru_cache(maxsize=1<<15)
        def op(m,h):
            return tuple(compose(m,h,w,c))
        bank=[]; col_ids=[]
        for r,labels_in,fields in all_inputs:
            for k,vec in enumerate(fields[str(p)]["kernel_sparse_columns"]):
                ans=defaultdict(int)
                for j,wgt in vec:
                    m,h,bid=labels_in[j]
                    if only_fibre is not None and bid!=only_fibre:
                        continue
                    for word,s,v in op(m,h):
                        if only_PBW is not None and word.bit_count()!=only_PBW:
                            continue
                        key=(word,s,bid)
                        ans[key]+=v*wgt
                bank.append({k:v%p for k,v in ans.items() if v%p})
                col_ids.append([r,k])
        if opposite:
            assert len(bank)==sum(z["mandatory_covariant_dimension"] for z in b["bands"].values())
        else:
            assert len(bank)==b["total_stabilizer_input_dimension"]
        row_keys=sorted(set().union(*bank)); n=len(row_keys)
        ri={key:j for j,key in enumerate(row_keys)}
        rows=[{} for _ in row_keys]
        payload=bytearray()
        for c,col in enumerate(bank):
            for k,v in sorted(col.items()):
                r=ri[k]; rows[r][c]=v
                payload.extend(struct.pack("<IIH",r,c,v))
        (out/f"metric-{p}.coo").write_bytes(payload)
        packed=json.dumps({"row_word_metric_fibre":row_keys,"column_PBW_degree_and_basis_ordinal":col_ids},separators=(",",":"))+"\n"
        (out/f"keys-{p}.json").write_text(packed)
        answer=solve(rows,len(bank),p)
        results[str(p)]={"i":i,"rows":n,"columns":len(bank),"entries":len(payload)//10,
                         "row_payload_sha256":sha256(payload).hexdigest(),
                         "keys_sha256":sha256(packed.encode()).hexdigest(),**answer}
        print(sector,p,n,len(bank),answer["rank"],answer["nullity"],flush=True)
    receipt={"schema":"11d-frozen-universal-pair-literal-metric-residual-v1","sector":sector,
             "opposite_pair":opposite,"passive_fibre_only":only_fibre,"metric_PBW_only":only_PBW,
             "stage_sha256":pin,"input_basis_sha256":sha256(basis_raw).hexdigest(),
             "clifford_sha256":GAMMA_PIN,"metric_sha256":METRIC_PIN,
             "ordinary_curvature_sector":"Riemann","row_readout":"R_{1a,1b}","global_integer_scale":den,
             "independent_direct_double_curl_checks":direct,"invariant_bracket_on_all_pair_root_actions":18,
             "fields":results,"full_literal_F_residual_computed":False}
    (out/"receipt.json").write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for n in ("stage","basis","clifford","metric","output"):
        p.add_argument(n,type=Path)
    p.add_argument("--fibre",type=int)
    p.add_argument("--metric-pbw",type=int)
    a=p.parse_args()
    run(a.stage,a.basis,a.clifford,a.metric,a.output,a.fibre,a.metric_pbw)
