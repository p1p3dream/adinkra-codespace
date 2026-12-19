#!/usr/bin/env python3
"""Exact q3 theta20 common-parameter h4 jets via filtered exterior rotor."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

from p06_grade14_first_hook_common_jets import transform
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade24_h3_f1_probe import GAMMA

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade14-q3-theta20-20100-copies.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
CPP = ROOT / "scripts/offshell11/p06_grade14_filtered_rotor_n4.cpp"
EXE = ROOT / "results/p06_grade14_filtered_rotor_n4"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path,magic):
    b=path.read_bytes();assert b[:8]==magic
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))


def write(path,magic,data):
    path.write_bytes(magic+struct.pack("<I",len(data))+
                     b"".join(struct.pack("<Iq",m,v) for m,v in sorted(data.items())))


def main():
    source=json.loads(SOURCE.read_text());assert source["passed"]
    gb=GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    g=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    inverse=np.eye(32,dtype=np.int64)-g[0]@(g[1]+g[6])
    opts={i:[(j,int(inverse[j,i])) for j in range(32) if inverse[j,i]] for i in range(32)}
    assert all(len(v)==2 and {j<16 for j,c in v}=={True,False} for v in opts.values())
    opts_path=P06/"actual-image-curvature-fourform-grade14-q3-h4-filtered-rotor-options.bin"
    options=[]
    for i in range(32):
        rad=next((j,c) for j,c in opts[i] if j<16)
        act=next((j,c) for j,c in opts[i] if j>=16)
        options.extend((*rad,*act))
    opts_path.write_bytes(struct.pack("<128i",*options))
    EXE.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run(["clang++","-O3","-std=c++17",str(CPP),"-o",str(EXE)],check=True)
    entries=[]
    for copy in (1,3):
        item=next(e for e in source["entries"] if e["archive_copy"]==copy)
        positive_path=ROOT/item["positive_D5_payload"]
        assert sha(positive_path)==item["positive_D5_sha256"]
        positive=load(positive_path,b"P06G14L1")
        for root in (2,1,0):positive=source_step(positive,root,False)
        formal=formal_from_theta(positive,20)
        assert len(formal)==len(positive) and all(m.bit_count()==12 for m in formal)
        input_path=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-formal.bin"
        write(input_path,b"P06F14I1",formal)
        # A completely separate Python exterior transform on eight source terms
        # is a coefficient/phase canary for the C++ filtered implementation.
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-rotor-sample.bin"
        sample_out=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-rotor-sample-out.bin"
        write(sample_path,b"P06F14I1",sample)
        sample_run=subprocess.run([str(EXE),str(sample_path),str(opts_path),str(sample_out)],
                                  check=True,capture_output=True,text=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==4}
        assert load(sample_out,b"P06F14O1")==expected
        raw_out=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-rotor-numerator.bin"
        full_run=subprocess.run([str(EXE),str(input_path),str(opts_path),str(raw_out)],
                                check=True,capture_output=True,text=True)
        numerator=load(raw_out,b"P06F14O1")
        assert numerator and all(v%2==0 for v in numerator.values())
        actual={m:v//2 for m,v in numerator.items()}
        payload=P06/f"actual-image-curvature-fourform-grade14-q3-theta20-20100-copy{copy}-common-h4-split.bin"
        write(payload,b"P06H14J1",actual)
        entries.append({"copy":copy,"theta_degree":20,"formal_degree":12,"momentum_degree":3,
                        "radical_degree":4,"s_order":0,"height":4,
                        "common_parameter_factor":"1/2 from i_p(w1 wedge B)=B/2",
                        "positive_D5_terms":len(positive),"formal_terms":len(formal),
                        "split_h4_terms":len(actual),"first_cell":list(min(actual.items())),
                        "max_abs":max(map(abs,actual.values())),
                        "sample_run":sample_run.stdout.strip(),"full_run":full_run.stdout.strip(),
                        "positive_D5_sha256":sha(positive_path),"formal_sha256":sha(input_path),
                        "sample_input_sha256":sha(sample_path),"sample_output_sha256":sha(sample_out),
                        "rotor_numerator_sha256":sha(raw_out),
                        "payload":str(payload.relative_to(ROOT)),"payload_sha256":sha(payload)})
        print(copy,len(formal),len(actual),full_run.stdout.strip(),flush=True)
    receipt={"schema":"p06-grade14-q3-h4-filtered-jets-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
             "filtered_rotor":"Each of 12 formal generators has one radical and one active image; enumerate exactly C(12,4)=495 choices per mask, preserving exterior signs and integer coefficients.",
             "entries":entries,"source_receipt_sha256":sha(SOURCE),"gamma_sha256":sha(GAMMA),
             "options_sha256":sha(opts_path),"C_plus_plus_sha256":sha(CPP),"compiled_sha256":sha(EXE),
             "scope":"Exact q3 theta20 20100 two-copy common-input h4 split-source blocks and independent Python eight-mask canaries. No Fhat selector, C_sigma correction, or full grade14 conclusion."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
