#!/usr/bin/env python3
"""Strip the literal invariant p^2 from the four null-silent trace columns and test descent."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from struct import pack
import subprocess
import numpy as np

from audit_p0_capture_and_weyl_scalar import DT
from audit_ordinary_null_weyl_rank import rank
from extend_ordinary_weyl_null_prime_replay import rows
from replay_ordinary_null_weyl_dependencies import P,check_null_chart,sha


def obj(p):
    return json.loads(p.read_text())


def write(p,x):
    with p.open("x") as f:json.dump(x,f,indent=2,sort_keys=True);f.write("\n")


def invariant(chart):
    z=[[(Fraction(*e[:2]),Fraction(*e[2:])) for e in r]
       for r in chart["matched_cartesian_p_in_primal"]]
    out={}
    for a,b in combinations_with_replacement(range(11),2):
        v=Fraction(0);j=Fraction(0)
        for k in range(11):
            x,y=z[k][a]
            s,t=z[k][b]
            factor=(-1 if k==0 else 1)*(1 if a==b else 2)
            v+=factor*(x*s-y*t)
            j+=factor*(x*t+y*s)
        assert j==0
        if v:out[a,b]=v
    assert out=={(0,1):1,(2,3):-1,(4,5):1,(6,7):-1,(8,9):1,(10,10):Fraction(-1,4)}
    return out


def coalesced(raw,a,b):
    s=raw[(raw["a"]==a)&(raw["b"]==b)]
    lo=s["lo"].view("<i8")
    assert len(s) and np.all(s["hi"]==np.where(lo<0,np.uint64(2**64-1),np.uint64(0)))
    assert int(lo.min())>-(1<<61) and int(lo.max())<(1<<61)
    key=(s["spin"].astype(np.uint64)<<32)|s["mask"]
    order=np.argsort(key)
    keys=key[order]
    assert np.all(keys[1:]>keys[:-1]), "one retained trace word should give unique keys"
    return keys,lo[order]


def produce(source,card,chart,dest,j,sample):
    expected=obj(card)
    raw=np.memmap(source,dtype=DT,mode="r")
    assert expected["ordinals"]==[j] and expected["raw_terms_by_lane"]==[len(raw)]
    assert expected["source_reciprocal_sha256"]==sample["producer_reciprocal_sha256"]
    assert expected["source_group_sha256"]==sample["source_group_sha256"]
    assert expected["source_pbw_plan_sha256"]==sample["producer_pbw_plan_sha256"]
    assert expected["next_word"]==1
    assert np.all(raw["spin"]<32)
    family=b"adynkra-11d-second-momentum-gpu-fx-v3-one-seed"
    hs=sha256(family+b"\0streamed-source-terms-v1\0")
    with source.open("rb") as f:
        for p in iter(lambda:f.read(8<<20),b""):hs.update(p)
    labels=b"00000 00100 00010 40000 02000 10002 01100 20100 12000 31000 20010 01002 20002 30100 11100 30010 11010 30002 11002".split()
    source_identity,=expected["source_sha256_by_lane"]
    prefix=family+b"\0bounded-streamed-source-v1\0"+pack("<Q",j)
    label,copy=next((label,copy) for label in labels for copy in range(1,7)
                    if sha256(prefix+label+pack("<QQ",copy,len(raw))+hs.digest()).hexdigest()==source_identity)
    keys,base=coalesced(raw,0,1)
    assert np.all(base) and sum(((raw["a"]==a)&(raw["b"]==b)).sum() for a,b in chart)==len(raw)
    for (a,b),weight in chart.items():
        k,z=coalesced(raw,a,b)
        assert np.array_equal(k,keys)
        q=Fraction(weight)
        assert np.array_equal(q.denominator*z,q.numerator*base)
    n=len(keys)
    with dest.open("xb") as f:
        for begin in range(0,n,1<<18):
            k=keys[begin:begin+(1<<18)]
            x=base[begin:begin+(1<<18)]
            row=np.zeros(len(k),dtype=DT)
            # The packed loader sees no source momentum factor because
            # this is the coefficient of q removed, not a momentum jet.
            row["spin"]=(k>>32).astype(np.uint8)
            row["mask"]=k.astype("<u4")
            row["lo"]=x.view("<u8")
            row["hi"]=np.where(x<0,np.uint64(2**64-1),np.uint64(0))
            f.write(row.tobytes())
    return {"source_card_sha256":sha(card),"source_bytes_sha256":sha(source),"literal_q_multiplier_terms":n,
            "authenticated_source_label":label.decode(),"authenticated_source_copy":copy,
            "deflated_sha256":sha(dest),"raw_terms":len(raw),"same_exact_factor_across_all_pairs":True}


def main():
    p=ArgumentParser(description=__doc__)
    for name in ("root","chart","output"):p.add_argument(name,type=Path)
    args=p.parse_args()
    root=args.root.resolve()
    out=args.output.resolve()
    out.mkdir(exist_ok=False,parents=True)
    p0=root/"p0-weyl"
    traces=p0/"trace-deflation"
    binary=p0/"physical-Euler-continuation/combo-one-field"
    probe=p0/"route.txt"
    table=root/"exact-export/tables.bin"
    check_null_chart(table)
    q=invariant(obj(args.chart))
    captures={}
    measured=[]
    prime=P[0]
    for j,g in ((15,10),(17,12),(19,14),(21,16)):
        source=(root/"exact-export" if j<=17 else traces/("source" if j==19 else "source-group16"))
        dest=out/f"dep{j}";dest.mkdir(exist_ok=False)
        raw=source/f"exact-source-column-{j:02}.bin"
        card,=(source/"lowest-scalar-forms/leading").glob(f"leading-g{g:02}-*.json")
        trace=obj(root/f"p0-full/exact-source-column-{j:02}.json")
        assert trace["compact_terms"]==0
        d=dest/"detraised.bin"
        captures[j]=produce(raw,card,q,d,j,trace)
        link=dest/"weighted.txt"
        link.write_text(str(d)+" "+" ".join("1 0" for _ in P)+"\n")
        f=dest/"residual.jsonl"
        with f.open("x") as log:
            subprocess.run([binary,table,probe,link,dest,"first-field"],check=True,stdout=log)
        r=obj(f)
        assert r["prime"]==prime and r["routes"]==16 and not r["errors"]
        assert r["source_p0_squared_terms"]==captures[j]["literal_q_multiplier_terms"]
        m,h=rows(dest,prime,0)
        measured.append(m)
        captures[j]["projection_sha256"]=h
        captures[j]["uncompressed_nonzero_modular_rows"]=sum(r["all_nonzero_rows_by_PBW_degree_0_32"])
        print("detraised column",j,"rank field nonzero residuals",captures[j]["uncompressed_nonzero_modular_rows"],flush=True)
    matrix=np.stack(measured,axis=1)
    rr,cc,d=rank(matrix,prime)
    r,c,test=rank(matrix[np.ix_(rr,cc)],prime)
    assert r==c==list(range(len(rr))) and any(d) and test==d
    result={"schema":"11d-frozen-77-ordinary-Weyl-trace-deflated-gauge-rank-v1",
            "detraised_full_Weyl_gauge_rank_lower_bound":len(cc),
            "probe_sha256":sha(probe),"binary_sha256":sha(binary),"cartesian_join_sha256":sha(args.chart),
            "invariant_q":[[a,b,str(Fraction(v))] for (a,b),v in q.items()],
            "source_columns":captures,"minor":{"prime":prime,"rows":rr,"columns":[[15,17,19,21][j] for j in cc],
                                               "determinant":d},
            "scope":"Nonzero rank of detraised null section is a necessary obstruction to polynomial descent of q times these columns over the full momentum ring. Does not infer the fate of the remaining X5 line or construct F/K."}
    write(out/"sealed.json",result)
    print("Detraised Weyl gauge rank lower bound",len(cc),flush=True)


if __name__=="__main__":
    main()
