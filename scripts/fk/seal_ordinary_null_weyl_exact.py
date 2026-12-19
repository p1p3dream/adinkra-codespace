#!/usr/bin/env python3
"""Seal rank and a complete characteristic-zero kernel of the literal null Weyl row."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd,prod
import json
from pathlib import Path

import numpy as np

from audit_ordinary_null_weyl_rank import rank
from replay_ordinary_null_weyl_dependencies import P,sha


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("candidates","base_rank","columns","route","tables","schedule","output"):
        p.add_argument(k,type=Path)
    p.add_argument("replays",type=Path,nargs="+")
    a=p.parse_args()
    cand=json.loads(a.candidates.read_text())
    report=json.loads(a.base_rank.read_text())
    assert cand["base_rank_sha256"]==sha(a.base_rank)
    assert not cand["failed_lifts"] and report["columns"]==list(range(77))
    assert cand["reconstruction_primes"]==P
    piv=cand["pivots"]
    assert piv==report["fields"][0]["pivot_columns"] and len(set(piv))==len(piv)
    first=report["fields"][0]
    prime=first["prime"]
    packets=[]
    for j in piv:
        b=(a.columns/f"weyl-c{j:02}-p{prime}.rows").read_bytes()
        assert sha256(b).hexdigest()==first["rows_sha256"][str(j)]
        packet=np.frombuffer(b,dtype="<u4").reshape(4096,2)
        assert np.all(packet<prime)
        packets.append(packet)
    rows=first["selected_buckets"]
    m=np.stack(packets,axis=1)[rows].astype(np.int64)
    rr,cc,det=rank(m,prime)
    assert rr==cc==list(range(len(piv))) and det==first["minor_determinant"] and any(det)
    free=set(range(77))-set(piv)
    basis=cand["vectors"]
    assert {x["free_column"] for x in basis}==free and len(basis)==len(free)
    pins={p.name:sha(p) for p in (a.route,a.tables,a.schedule)}
    verified={}
    for v in basis:
        j=v["free_column"]
        line=v["vector"]
        assert len({k for k,_,_ in line})==len(line)
        assert all(k in piv or k==j for k,_,_ in line)
        assert all(x or y for _,x,y in line) and any(k==j for k,_,_ in line)
        valid=[]
        for root in a.replays:
            f=root/f"dep{j}"/"sealed.json"
            if not f.is_file():continue
            c=json.loads(f.read_text())
            if not c["characteristic_zero_identity"] or c["combination"]!=line:continue
            assert c["free_column"]==j and int(c["primorial"])==prod(P)
            assert 0<=int(c["integer_coefficient_bound"])<prod(P)
            assert gcd(int(c["common_denominator"]),prod(P))==1
            assert {int(k):n for k,n in c["counts_by_prime"].items()}==dict.fromkeys(P,0)
            rd=f.with_name("residual.jsonl")
            assert all(c["cards_and_plan_hashes"][k]==v for k,v in pins.items())
            assert c["cards_and_plan_hashes"]["residual.jsonl"]==sha(rd)
            rs=[json.loads(z) for z in rd.read_text().splitlines()]
            assert [r["prime"] for r in rs]==P
            for r in rs:
                assert r["routes"]==16 and not r["errors"]
                # Degree 12 input, one left D, two right Ds. Degrees
                # above 15 are impossible even in legacy 0..16 packets.
                if "all_nonzero_rows_by_PBW_degree_0_32" in r:
                    counts=r["all_nonzero_rows_by_PBW_degree_0_32"]
                    assert len(counts)==33
                else:
                    counts=r["all_nonzero_rows_by_PBW_degree_0_16"]
                    assert len(counts)==17
                assert not any(counts)
            valid.append({"receipt_sha256":sha(f),"residual_sha256":sha(rd)})
        assert valid,(j,"no verified matching literal replay")
        verified[j]=valid
    result={"schema":"11d-ordinary-null-Weyl-characteristic-zero-exact-rank-v1",
            "columns":77,"rank_characteristic_zero":len(piv),
            "nullity_characteristic_zero":len(basis),"kernel_basis":basis,
            "projected_minor":{"prime":prime,"columns":piv,"buckets":rows,"determinant":det},
            "literal_zero_certificates":verified,"kernel_candidates_sha256":sha(a.candidates),
            "base_rank_sha256":sha(a.base_rank),"pinned_inputs":pins,
            "scope":"Complete ordinary Weyl scalar descent at the pure B5 null chart. No ordinary four-form or Rarita upper bound."}
    with a.output.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print(f"Exact ordinary Weyl rank {len(piv)}, nullity {len(basis)}")


if __name__=="__main__":
    main()
