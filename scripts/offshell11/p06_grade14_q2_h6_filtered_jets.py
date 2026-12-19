#!/usr/bin/env python3
"""Preflight exact q2 theta18 common-parameter h6 jets with N6 rotor filter."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

from p06_grade14_first_hook_common_jets import transform
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_grade24_h3_f1_probe import GAMMA
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
SOURCE=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
EXE=ROOT/"results/p06_grade14_filtered_rotor_generic"
CPP=ROOT/"scripts/offshell11/p06_grade14_filtered_rotor_generic.cpp"
OUT=P06/"actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p,magic):
    b=p.read_bytes();assert b[:8]==magic
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))


def write(p,magic,state):
    p.write_bytes(magic+struct.pack("<I",len(state))+
                  b"".join(struct.pack("<Iq",m,v) for m,v in sorted(state.items())))


def main():
    full=json.loads(SOURCE.read_text());assert full["passed"]
    gb=GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    g=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    inverse=np.eye(32,dtype=np.int64)-g[0]@(g[1]+g[6])
    opts={i:[(j,int(inverse[j,i])) for j in range(32) if inverse[j,i]] for i in range(32)}
    assert all(len(v)==2 and {j<16 for j,c in v}=={True,False} for v in opts.values())
    opt_path=P06/"actual-image-curvature-fourform-grade14-q2-h6-inverse-rotor-options.bin"
    vals=[]
    for i in range(32):
        vals.extend((*next(x for x in opts[i] if x[0]<16),
                     *next(x for x in opts[i] if x[0]>=16)))
    opt_path.write_bytes(struct.pack("<128i",*vals))
    subprocess.run(["clang++","-O3","-std=c++17",str(CPP),"-o",str(EXE)],check=True)
    specs=["q2-theta18-00010","q2-theta18-00010-copy1","q2-theta18-10100"]
    entries=[]
    for name in specs:
        path=P06/f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        gpu=read(path,b"P06PSGH1")
        positive=reconstruct(gpu,18,-1)
        for root in (2,1,0):positive=source_step(positive,root,False)
        formal=formal_from_theta(positive,18)
        assert formal and all(m.bit_count()==14 for m in formal)
        formal_path=P06/f"actual-image-curvature-fourform-grade14-{name}-common-formal.bin"
        write(formal_path,b"P06F14I1",formal)
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f"actual-image-curvature-fourform-grade14-{name}-h6-rotor-sample.bin"
        sample_out=P06/f"actual-image-curvature-fourform-grade14-{name}-h6-rotor-sample-out.bin"
        write(sample_path,b"P06F14I1",sample)
        subprocess.run([str(EXE),str(sample_path),str(opt_path),str(sample_out),"6"],check=True,capture_output=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==6}
        assert read(sample_out,b"P06F14O1")==expected
        numerator_path=P06/f"actual-image-curvature-fourform-grade14-{name}-common-h6-rotor-numerator.bin"
        run=subprocess.run([str(EXE),str(formal_path),str(opt_path),str(numerator_path),"6"],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b"P06F14O1")
        assert numerator and all((m&65535).bit_count()==6 and m.bit_count()==14 for m in numerator)
        even=all(v%2==0 for v in numerator.values())
        actual={m:(v//2 if even else v) for m,v in numerator.items()}
        denominator=1 if even else 2
        payload=P06/f"actual-image-curvature-fourform-grade14-{name}-common-h6-split.bin"
        write(payload,b"P06H14J1",actual)
        entries.append({"name":name,"theta_degree":18,"formal_degree":14,"momentum_degree":2,
                        "radical_degree":6,"s_order":0,"height":6,
                        "common_parameter_factor":"1/2 from i_p(w1 wedge B)=B/2",
                        "stored_split_coefficient_denominator":denominator,
                        "gpu_sha256":sha(path),"positive_D5_terms":len(positive),
                        "formal_terms":len(formal),"split_h6_terms":len(actual),
                        "first_cell":list(min(actual.items())),
                        "sample_output_sha256":sha(sample_out),"full_run":run.stdout.strip(),
                        "formal_sha256":sha(formal_path),"numerator_sha256":sha(numerator_path),
                        "payload":str(payload.relative_to(ROOT)),"payload_sha256":sha(payload)})
        print(name,len(formal),len(actual),run.stdout.strip(),flush=True)
    receipt={"schema":"p06-grade14-q2-h6-filtered-jets-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
             "filtered_rotor":"Each 14-form mask has exactly C(14,6)=3003 radial-choice terms in the N6 block; C++ exterior signs checked against Python on eight full masks per source.",
             "entries":entries,"source_rank_sha256":sha(SOURCE),"gamma_sha256":sha(GAMMA),
             "options_sha256":sha(opt_path),"cpp_sha256":sha(CPP),"compiled_sha256":sha(EXE),
             "scope":"Exact three q2 theta18 common-input h6 split-source preflight; target Fhat, correction and selector remain untested. The three other h6 geometric channels are separate."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
