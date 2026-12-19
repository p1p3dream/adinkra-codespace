#!/usr/bin/env python3
"""Authenticate the full literal rank output and matched wall-clock replays."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean


def seal(root, upper, quad, allow_partial=False):
    def compare(reference, names):
        payloads={p.name:p.read_bytes() for p in reference.glob("rows-*.json")}
        rec=(reference/"receipt.json").read_bytes()
        r=json.loads(rec)
        assert set(payloads)=={f"rows-{p}.json" for p in r["fields"]}
        for p,z in r["fields"].items():
            assert sha256(payloads[f"rows-{p}.json"]).hexdigest()==z["matrix_sha256"]
        trials=[]
        for leaf,gpu in names:
            p=root/leaf
            if allow_partial and not (p/"timing.json").is_file():
                continue
            for k,x in payloads.items():
                assert x==(p/k).read_bytes(),(p,k)
            assert (p/"receipt.json").read_bytes()==rec
            z=json.loads((p/"timing.json").read_bytes())
            assert bool(z["cuda_library_sha256"])==gpu and z["device_literal_banks"]==gpu
            assert set(z["fields"])==set(r["fields"])
            assert not z["complete_device_bank_controls_per_field"]
            w=z["worker_wall_seconds"]
            assert w>0
            for field,a in z["fields"].items():
                assert a["banks"]==r["fields"][field]["raw_threeform_components_used"]
                for stage in ("device_setup_seconds","literal_bank_seconds","exterior_transform_seconds",
                              "sparse_pullback_seconds"):
                    assert 0<=a[stage]<=w
                if gpu:
                    assert a["literal_bank_seconds"]==0
                    assert 0<a["exterior_CUDA_seconds"]<=a["exterior_transform_seconds"]
            trials.append(dict(trial=leaf,device="CUDA" if gpu else "CPU",**z))
        means={k:mean(t["worker_wall_seconds"] for t in trials if t["device"]==k)
               for k in {t["device"] for t in trials}}
        ratio=means["CPU"]/means["CUDA"] if set(means)=={"CPU","CUDA"} else None
        return dict(variant_count=len(trials),mean_wall_seconds=means,speedup=ratio,
                    source_columns={p:x["columns"] for p,x in r["fields"].items()},
                    separating_rows=len(r["rows"]),literal_reference_sha256=sha256(rec).hexdigest(),
                    identical_curvature_and_receipt_bytes=True,trials=trials)

    a=compare(upper,[(f"upper-wall-abba-{i}",i in (1,2)) for i in range(4)])
    b=compare(quad,[("quad-cuda-fused",True),("quad-cpu-reference",False)])
    return dict(schema="11d-frozen-strict-Rarita-literal-wall-benchmark-v1",
                complete=a["variant_count"]==4 and b["variant_count"]==2,
                concurrent_canonical_cubic_gpu_worker=True,
                upper_ABBA=a,full_quadratic=b)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","upper","quad","destination"):
        p.add_argument(k,type=Path)
    p.add_argument("--allow-partial",action="store_true")
    a=p.parse_args()
    z=seal(a.root,a.upper,a.quad,a.allow_partial)
    with a.destination.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
