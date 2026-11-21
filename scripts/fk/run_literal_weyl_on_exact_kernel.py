#!/usr/bin/env python3
"""Verify the literal ordinary Weyl output of every exact null-Weyl descent vector."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
from math import gcd,prod
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from replay_ordinary_null_weyl_dependencies import P,sha


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("root",type=Path)
    args=a.parse_args()
    root=args.root.resolve()
    w=root/"p0-weyl"
    run=w/"physical-Euler-continuation"
    out=run/"exact-Weyl-basis-literal"
    out.mkdir(exist_ok=False)
    cert=w/"weyl-exact-replay/sealed-rank-36.json"
    exact=json.loads(cert.read_text())
    assert exact["rank_characteristic_zero"]==36 and exact["nullity_characteristic_zero"]==41
    assert (run/"canaries.finished_utc").is_file()
    cands=out/"basis.json"
    basis=exact["kernel_basis"]
    cands.write_text(json.dumps({"vectors":basis,"exact_Weyl_descent_sha256":sha(cert)},
                                 indent=2,sort_keys=True)+"\n")
    origins=root/"p0-full"
    population=sorted({j for v in basis for j,_,_ in v["vector"]})
    def name(j):return f"exact-source-column-{j:02}.bin"
    cards={j:json.loads((origins/name(j)).with_suffix(".json").read_text()) for j in population}
    total=sum(cards[j]["compact_terms"]*23 for j in population)
    assert shutil.disk_usage("/dev/shm").free>total+2**30
    probe=w/"route.txt"
    tables=root/"exact-export/tables.bin"
    schedule=root/"ordinary-p0-schedule.json"
    binary=run/"combo-literal"
    measured={}
    with tempfile.TemporaryDirectory(prefix="fk-Weyl-exact-",dir="/dev/shm") as tmp:
        cache=Path(tmp)
        def stage(j):
            original=origins/name(j)
            raw=cache/name(j)
            compressed=Path(str(original)+".zst")
            if compressed.is_file():
                with raw.open("xb") as f:subprocess.run(["zstd","-qdc",compressed],stdout=f,check=True)
            else:
                raw.symlink_to(original)
            assert raw.stat().st_size==23*cards[j]["compact_terms"]
            assert sha(raw)==cards[j]["rows_sha256"]
            raw.with_suffix(".json").symlink_to(original.with_suffix(".json"))
        with ThreadPoolExecutor(max_workers=3) as pool:
            for _ in pool.map(stage,population):pass
        print("Verified transient stages",len(population),"bytes",total,flush=True)
        for v in sorted(basis,key=lambda v:sum(cards[j]["compact_terms"] for j,_,_ in v["vector"])):
            j=v["free_column"]
            size=sum(cards[c]["compact_terms"]*23 for c,_,_ in v["vector"])
            need=max(8000,3600+size//2**20)
            while int(subprocess.check_output(["nvidia-smi","-i","0","--query-gpu=memory.free",
                                               "--format=csv,noheader,nounits"],text=True))<need:
                time.sleep(4)
            f=out/f"dep{j}"
            print(f"literal Weyl direction {j}, bytes {size}",flush=True)
            subprocess.run(["python3",run/"replay_ordinary_null_weyl_dependencies.py",cands,cache,
                            schedule,probe,tables,binary,f,str(j),"--literal"],check=True)
            rec=f/"sealed.json"
            c=json.loads(rec.read_text())
            assert c["evaluation"]=="literal" and c["curvature"]=="weyl"
            assert c["combination"]==v["vector"] and c["free_column"]==j
            assert int(c["primorial"])==prod(P) and 0<=int(c["integer_coefficient_bound"])<prod(P)
            assert gcd(c["common_denominator"],prod(P))==1
            pins=c["cards_and_plan_hashes"]
            assert all(pins[filepath.name]==sha(filepath) for filepath in
                       (cands,schedule,probe,tables,binary,f/"residual.jsonl"))
            measured[j]={"seal_sha256":sha(rec),"residual_sha256":sha(f/"residual.jsonl"),
                         "literal_Weyl_zero":c["characteristic_zero_identity"],
                         "zero_highest_source":c["exact_zero_null_source"]}
    assert set(measured)=={v["free_column"] for v in basis}
    n=sum(x["literal_Weyl_zero"] for x in measured.values())
    result={"schema":"11d-ordinary-null-literal-Weyl-check-of-exact-gauge-kernel-v1",
            "source_literal_receipts":measured,"exact_Weyl_descent_sha256":sha(cert),
            "pinned_Weyl_route_sha256":sha(probe),"literal_Weyl_zero_directions":n,
            "literal_Weyl_zero_on_entire_descent_kernel":n==len(basis),
            "scope":"Literal ordinary Weyl operator, not just its scalar-gauge residual, on the complete gauge-descent kernel at pure null p0."}
    with (out/"sealed.json").open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print(f"Literal Weyl zero on {n} of {len(basis)} directions",flush=True)


if __name__=="__main__":
    main()
