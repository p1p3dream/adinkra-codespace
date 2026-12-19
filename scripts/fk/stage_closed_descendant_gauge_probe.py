#!/usr/bin/env python3
"""Stage the literal A3(K) tensor needed by the closure-preserving split."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct

from stage_certified_gauge_curvature_replay import packed_gamma, raw_certified_gauge
from weight5_fourform_templates import patterns, template

TRIPLES = [(16,1,0), (23,3,0), (17,1,0)]
CANDIDATES = [(0,66),(3,-77),(4,-11),(54,-352),(56,864)]
EXACT = [(51,1)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("lifts",type=Path)
    ap.add_argument("certificate",type=Path)
    ap.add_argument("output",type=Path)
    arg=ap.parse_args()
    raw,lift,_=raw_certified_gauge(arg.lifts)
    cert=arg.certificate.read_bytes()
    d=json.loads(cert)
    assert d["joint_fourform_potential_kernel"][1]==[66,-77,-11,0,0,0,-352,864]
    assert d["source_basis_sha256"]==sha256(raw).hexdigest()
    cases=[(i,k,l,e) for i in (0,1) for k,l,e in patterns(i)]
    cases.append((2,3,0,()))
    assert len(cases)==57
    forms=list(combinations(range(11),3))
    masks=sorted({(1<<a)|(1<<b) for triple in TRIPLES for a,b in combinations(triple,2)})
    rows=[[],[],[]]
    for v,candidate in enumerate([CANDIDATES,EXACT]):
        for c,mul in candidate:
            kind,k,l,edges=cases[c]
            for j,form in enumerate(forms):
                records=template(form,kind,edges) if kind!=2 else [(sum(1<<i for i in form),0,11,11,1)]
                for k,l,h,p,z in records:
                    rows[kind].append((v,j,k,l,h,p,mul*z))
    blob=b"FKPOT516"+struct.pack("<5I",len(forms),len(masks),*[len(a) for a in rows])
    blob+=packed_gamma()+lift
    blob+=struct.pack(f"<{len(masks)}I",*masks)
    blob+=b"".join(struct.pack("<7i",*term) for batch in rows for term in batch)
    arg.output.write_bytes(blob)
    print(json.dumps({"schema":"11d-closed-descendant-gauge-potential-input-v1",
                      "source_cert_sha256":sha256(cert).hexdigest(),"basis_sha256":sha256(raw).hexdigest(),
                      "payload_sha256":sha256(blob).hexdigest(),"momentum":0,
                      "triple_controls":TRIPLES,"ordered_pair_masks":masks,
                      "three_form_indices":forms,"record_counts":[len(a) for a in rows],
                      "potential_candidates":[CANDIDATES,EXACT]},indent=2))


if __name__=="__main__":
    main()
