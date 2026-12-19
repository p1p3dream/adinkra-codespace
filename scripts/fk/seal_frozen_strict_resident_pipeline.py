#!/usr/bin/env python3
"""Seal exact row parity across the staged CUDA strict-curvature paths."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_frozen_opposite_pair_membership import elimination


def seal(work, sources):
    def read(path):
        raw=path.read_bytes()
        return raw,json.loads(raw)

    bench=work/"strict-rarita-gpu-benchmark"
    comparison_raw,comparison=read(bench/"matched-upper-and-full-bank-vs-cpu.json")
    assert comparison["complete"] and comparison["concurrent_canonical_cubic_gpu_worker"]
    cases=(
        ("upper",work/"Rarita-linear-upper-R",1,52,("257","509")),
        ("quad",sources/"Rarita-complete.ocW1m96j/rarita",96,2663,("257",)),
        ("linear-rarita",work/"Rarita-linear-complete/rarita",96,1864,("257",)),
        ("linear-einstein",work/"Einstein-linear-complete/rarita",36,628,("257",)))
    result={}
    for tag,ref,nrows,ncols,primes in cases:
        refraw,r=read(ref/"receipt.json")
        assert set(r["fields"])==set(primes) and len(r["rows"])==nrows
        tapes={}
        controls={}
        for p in primes:
            z,rows=read(ref/f"rows-{p}.json")
            assert sha256(z).hexdigest()==r["fields"][p]["matrix_sha256"]
            assert r["fields"][p]["columns"]==ncols and len(rows)==nrows
            n=int(p)
            M=np.zeros((nrows,ncols),dtype=np.int64)
            for i,row in enumerate(rows):
                for k,v in row.items():
                    assert 0<=int(k)<ncols and 0<v<n
                    M[i,int(k)]=v
            _,piv=elimination(M,n)
            assert len(piv)==r["fields"][p]["rank"]==nrows
            M[-1]=M[0] if nrows>1 else 0
            assert len(elimination(M,n)[1])==nrows-1
            controls[p]={"independent_rank":nrows,"mutation_rank":nrows-1,"pivot_columns":piv}
            tapes[p]=z
        stages={}
        for kind in ("pullback","projection","rank"):
            q=bench/f"{kind}-integrated"/f"{tag}-gpu-{kind}"
            assert refraw==(q/"receipt.json").read_bytes()
            for p,z in tapes.items():
                assert z==(q/f"rows-{p}.json").read_bytes()
            b,t=read(q/"timing.json")
            assert t["device_literal_banks"] and t["device_sparse_pullback"]
            assert bool(t.get("device_source_basis"))==(kind!="pullback")
            assert bool(t.get("device_exact_rank"))==(kind=="rank")
            assert set(t["fields"])==set(primes)
            for p,a in t["fields"].items():
                assert a["banks"]==r["fields"][p]["raw_threeform_components_used"]
                assert a["sparse_pullback_seconds"]==a["literal_bank_seconds"]==0
                assert 0<a["sparse_pullback_CUDA_seconds"]<=a["device_form_and_pull_wall_seconds"]
                assert a["pullback_workspace_bytes"]<4*2**30
                if kind!="pullback":
                    assert a["source_basis_bytes"]<4*2**30 and a["source_basis_CUDA_seconds"]>0
                if kind=="rank":
                    assert a["rank_CUDA_seconds"]>0
            stages[kind]=dict(**t,timing_sha256=sha256(b).hexdigest())
        result[tag]=dict(reference_receipt_sha256=sha256(refraw).hexdigest(),rows=nrows,
                         columns=ncols,independent_rank_controls=controls,stages=stages)
    certs={}
    for tag,name,logname,primes in (
        ("upper","upper-rank-memcheck","upper-memcheck.log",("257","509")),
        ("quad","quad-rank-synccheck","quad-synccheck.log",("257",))):
        a=bench/"rank-integrated"
        log=(a/logname).read_bytes()
        assert b"ERROR SUMMARY: 0 errors" in log
        for n in ["receipt.json",*(f"rows-{p}.json" for p in primes)]:
            assert (a/name/n).read_bytes()==(a/f"{tag}-gpu-rank"/n).read_bytes()
        certs[logname]=sha256(log).hexdigest()
    old=comparison["full_quadratic"]["mean_wall_seconds"]
    new=result["quad"]["stages"]["rank"]["worker_wall_seconds"]
    return dict(schema="11d-frozen-strict-curvature-resident-pipeline-parity-v1",
                full_quadratic_wall_seconds={"CPU":old["CPU"],"banks_only":old["CUDA"],
                                             "resident":new},
                full_quadratic_wall_speedup=old["CPU"]/new,
                prior_matched_benchmark_sha256=sha256(comparison_raw).hexdigest(),
                exact_byte_parity=True,sanitizer_logs_sha256=certs,cases=result,
                administrative_host_preparation_remains=True,physical_F_K_claim=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("work","sources","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.work,a.sources)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
