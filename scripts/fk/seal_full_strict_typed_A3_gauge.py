#!/usr/bin/env python3
"""Seal the all-row CUDA gauge replay for the combined strict A3 map."""

import argparse
import hashlib
import json
from pathlib import Path


def parse(path):
    lines=path.read_text().splitlines()
    header=[line for line in lines if line.startswith("A3_rows ")]
    assert len(header)==1
    words=header[0].split()
    assert words[:5]==["A3_rows","165","coefficients_per_row","456302","bound"]
    bound=int(words[-1])
    assert 0<bound<2**63
    rows=[tuple(map(int,x.split())) for x in lines if x and x[0].isdigit()]
    assert [x[0] for x in rows]==list(range(165))
    assert all(len(x)==3 and min(x)>=0 and max(x[1:])<=bound for x in rows)
    return bound,rows


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","plan","fixture","native","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    d=a.directory
    plan_sha=sha(a.plan)
    assert plan_sha=="39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    assert sha(a.fixture)=="dc119591b22cca07d21cc6fb2001f2c647a5455a64099dfe6b4a2644824e57be"
    assert json.loads(a.native.read_bytes())["plan_sha256"]==plan_sha
    normal=parse(d/"normal.txt")
    assert all(not r[1] and not r[2] for r in normal[1])
    assert (d/"normal.txt").read_bytes()==(d/"repeat.txt").read_bytes()
    for mode in ("memcheck","synccheck"):
        txt=d/f"{mode}.txt"
        assert "ERROR SUMMARY: 0 errors" in txt.read_text()
        assert parse(txt)==normal
    bad=parse(d/"mutation.txt")
    assert bad[0]==normal[0] and all(r[1]>0 and r[2]>0 for r in bad[1])
    out={
        "schema":"11d-trace-compensated-all-A3-rows-gpu-gauge-seal-v1",
        "plan_sha256":plan_sha,
        "gauge_input_sha256":sha(a.fixture),
        "native_PBW_gauge_receipt_sha256":sha(a.native),
        "strict_A3_components":165,"ordinary_vector_parameters":11,
        "all_exact_PBW_coefficients":165*456302,"all_residuals_zero":True,
        "checked_signed_accumulator_bound":normal[0],
        "mutation_detected_in_components":sum(r[1]>0 for r in bad[1]),
        "mutation_nonzero_coefficients":sum(r[1] for r in bad[1]),
        "agreeing_modes":["normal","repeat","memcheck","synccheck"],
        "mode_SHA256":{n:sha(d/f"{n}.txt") for n in ("normal","repeat","memcheck","synccheck","mutation")},
        "device_kernel_ms":float((d/"normal-time.txt").read_text().split()[1])
    }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))
