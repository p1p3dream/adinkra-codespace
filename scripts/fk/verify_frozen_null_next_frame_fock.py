#!/usr/bin/env python3
"""Direct exact reconstruction, kernel replay and optional independent minors."""

import argparse
from collections import Counter
import ctypes as C
from fractions import Fraction as Q
from itertools import product
import json
from math import gcd, isqrt, lcm
from pathlib import Path

import numpy as np

from probe_frozen_null_next_frame_hook import isolate_scale,load_rows
from verify_descendant_prolongation_certificate import sha

PRIME=65537
N=144
B=16
COLS=N*B


def fock_tag(m):
    result=0
    for j in range(8):
        if m & (1<<j):
            result ^= j
    return result


POPS=np.array([m.bit_count() for m in range(256)],dtype=np.int64)
TAGS=[fock_tag(m) for m in range(256)]
BUCKETS={(b,p):np.array([m for m in range(256) if TAGS[m]==b and m.bit_count()%2==p],
                        dtype=np.int64) for b,p in product(range(8),range(2))}
OFFSET=np.empty(256,dtype=np.int64)
for ms in BUCKETS.values():
    assert len(ms)==16
    OFFSET[ms]=np.arange(16)
TAG_BANK=np.array(TAGS,dtype=np.int64)


def recover(v):
    # Normalized rational reconstruction on the split Gaussian image.
    bound=isqrt(PRIME//2)
    a,b,c,d=PRIME,v,0,1
    while b>bound:
        q,r=divmod(a,b)
        a,b,c,d=b,r,d,c-q*d
    assert d and abs(d)<=bound and gcd(b,d)==1 and (d*v-b)%PRIME==0
    return Q(b,d)


def read_rank(path,cols=COLS):
    lines=iter(path.read_text().splitlines())
    assert next(lines)==f"FKNULR01 {PRIME} {cols}"
    result={}
    for line in lines:
        sector,parity,root,rank,d,v,u=map(int,line.split())
        key=sector,parity
        assert key not in result and root in (256,PRIME-256)
        assert 0<=rank<=cols and 0<d<PRIME
        data=[tuple(map(int,next(lines).split())) for _ in range(rank)]
        assert len({j for _,_,j in data})==rank
        assert len({(n,m) for n,m,_ in data})==rank
        assert all(0<=j<cols and 0<=m<256 for _,m,j in data)
        result[key]={"determinant":d,"rank":rank,"i":root,"data":data,
                     "producer_rows_visited":v,"producer_sparse_updates":u}
    assert set(result)==set(product(range(8),range(2)))
    return result


def read_kernel(path,ranks,tags):
    cols=len(tags)*B
    lines=iter(path.read_text().splitlines())
    assert next(lines)==f"FKNULK01 {PRIME} {cols}"
    result={}
    for line in lines:
        sector,parity,root,count=map(int,line.split())
        key=sector,parity
        report=ranks[key]
        assert key not in result and root==report["i"] and count==cols-report["rank"]
        modes=[]
        for _ in range(count):
            f,n=map(int,next(lines).split())
            support={}
            for _ in range(n):
                k,v=map(int,next(lines).split())
                assert 0<=k<cols and k not in support and 0<v<PRIME
                exp=int(tags[f//B]&1)-int(tags[k//B]&1)
                support[k]=recover((v*pow(root,exp,PRIME))%PRIME)
            assert support[f]==1
            modes.append((f,support))
        free={j for j,_ in modes}
        assert len(free)==count and free|{j for _,_,j in report["data"]}==set(range(cols))
        assert all(free.intersection(u)=={f} for f,u in modes)
        result[key]=modes
    assert set(result)==set(ranks)
    return result


def template_bank(root):
    paths,L,h,m=load_rows(root)
    gamma=json.loads(paths["gamma"].read_bytes())["gamma_columns"]
    metric=json.loads(paths["metric"].read_bytes())
    m=isolate_scale(m,metric["h_component_labels"],16*N)
    assert len(L)==N
    ht=np.array([s^gamma[axis][0][0] for axis,s,_,_ in L],dtype=np.int64)
    rs={}
    for i,row in enumerate(h+m):
        if not row or 16*N in row:
            continue
        cost=lcm(*(Q(c).denominator for c in row.values()))
        d=np.array([j//N for j in row],dtype=np.int64)
        j=np.array([j%N for j in row],dtype=np.int64)
        cs=np.array([int(Q(c)*cost) for c in row.values()],dtype=np.int64)
        tags=set(ht[j]^d)
        assert len(tags)==1
        rs[i]=(tags.pop(),d,j,cs,cost)
    return paths,L,ht,rs


def dephased(template,ms,sector,ht):
    t,d,j,cs,cost=template
    bit=d//2
    ib=ms[None,:]^(1<<bit[:,None])
    assert ((TAG_BANK[ib]^((ht[j]>>1)&7)[:,None])==sector).all()
    minus=POPS[ms[None,:]&((1<<bit[:,None])-1)]&1
    minus^=((d&1)[:,None])*((ms[None,:]& (1<<bit[:,None]))==0)
    # The raw i^d0, source rephasing i^h0 and row rephasing i^-t0
    # give -1 only for d0=h0=1 with t0=0.
    if not (t&1):
        minus^=(d&1)[:,None]
    weights=np.where(minus,-cs[:,None],cs[:,None])
    return j[:,None]*B+OFFSET[ib],weights,cost


def verify_mode(key,modes,ranks,ht,all_rows,flint):
    sector,parity=key
    v=np.zeros((len(ht)*B,len(modes)),dtype=np.int64)
    scales=[]
    for i,(f,sol) in enumerate(modes):
        d=lcm(*(c.denominator for c in sol.values()))
        scales.append(d)
        for col,c in sol.items():
            assert abs(c*d)<2**60
            v[col,i]=int(c*d)
        assert v[f,i]==d
    max_v=max(abs(int(v.min())),abs(int(v.max()))) if modes else 0
    checks=0
    if modes:
        for t in all_rows.values():
            ms=BUCKETS[sector^((t[0]>>1)&7),parity^1]
            cols,coeff,_=dephased(t,ms,sector,ht)
            assert max_v*int(np.abs(coeff[:,0]).sum())<2**63
            residual=np.einsum("ab,abc->bc",coeff,v[cols],optimize=False)
            assert not residual.any(), key
            checks+=residual.size
    mod_verified=None
    if flint:
        selected=ranks["data"]
        det= C.CDLL(str(flint)).fk_integer_det_mod
        det.argtypes=[C.c_long,C.c_void_p,C.c_ulong]
        det.restype=C.c_ulong
        chosen=sorted(j for n,m,j in selected)
        ix={j:i for i,j in enumerate(chosen)}
        k=len(chosen)
        wire=np.zeros((k,k),dtype=np.int64)
        rp=0
        for i,(row,m,_) in enumerate(selected):
            t=all_rows[row]
            rp+=int(t[0]&1)
            assert m in BUCKETS[sector^((t[0]>>1)&7),parity^1]
            cs,coef,den=dephased(t,np.array([m],dtype=np.int64),sector,ht)
            factor=pow(den,-1,PRIME)
            for j,z in zip(cs[:,0],coef[:,0],strict=True):
                if j in ix:
                    wire[i,ix[j]]+=int(z)*factor%PRIME
        root=ranks["i"]
        cp=sum(int(ht[j//B]&1) for j in chosen)
        expected=ranks["determinant"]*pow(root,cp-rp,PRIME)%PRIME
        value=det(k,wire.ctypes.data,PRIME)
        assert expected==value!=0,(key,expected,value)
        mod_verified=int(value)
    return {"sector":sector,"parity":parity,"rank":ranks["rank"],
            "basis_size":len(modes),"independent_dephased_minor":mod_verified,
            "nonzero_counts":dict(Counter(len(sol) for _,sol in modes)),
            "all_exact_kernel_equations":checks,"max_scaled_kernel_entry":max_v}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("rank",type=Path)
    p.add_argument("kernel",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("basis",type=Path)
    p.add_argument("--flint",type=Path)
    a=p.parse_args()
    paths,L,ht,rows=template_bank(a.results)
    rank=read_rank(a.rank)
    modes=read_kernel(a.kernel,rank,ht)
    base={"schema":"11d-frozen-null-next-frame-exact-fock-basis-v2",
          "literal_input_sha256":{k:sha(v) for k,v in paths.items()},
          "frame_tags":ht.tolist(),"frame_labels":L,"dephasing":"H_j= i^(frame_tag mod 2)*Y_j",
          "sectors":{}}
    out={"schema":"11d-frozen-null-next-frame-exact-fock-replay-v2",
         "literal_input_sha256":base["literal_input_sha256"],
         "producer_rank_sha256":sha(a.rank),"producer_kernel_sha256":sha(a.kernel),
         "metric_templates_in_raw_lower_H":True,
         "scale_isolated_by_literal_metric_trace":True,
         "nonzero_templates":len(rows),"blocks":[]}
    for key in sorted(rank):
        m=modes[key]
        block=verify_mode(key,m,rank[key],ht,rows,a.flint)
        print(block,flush=True)
        out["blocks"].append(block)
        base["sectors"][f"{key[0]}:{key[1]}"]=[
            {"unit_free_column":f,
             "entries":[[j,c.numerator,c.denominator] for j,c in sorted(u.items())]}
            for f,u in m]
        a.basis.write_text(json.dumps(base,separators=(",",":"))+"\n")
        a.output.write_text(json.dumps(out,indent=2)+"\n")
    out["total_exact_basis_dimension"]=sum(b["basis_size"] for b in out["blocks"])
    out["total_exact_kernel_equations"]=sum(b["all_exact_kernel_equations"] for b in out["blocks"])
    out["basis_sha256"]=sha(a.basis)
    out["scope"]="All sixteen spin/occupation graded sectors of the next boost block in the radical-free active Clifford algebra, with the literal metric and two hooks zero."
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({"total_basis":out["total_exact_basis_dimension"],
           "coefficient_checks":out["total_exact_kernel_equations"]})


if __name__=="__main__":
    main()
