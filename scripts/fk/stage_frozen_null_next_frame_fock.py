#!/usr/bin/env python3
"""Stage the original metric and hook entries for the active Fock solve."""

import argparse
import json
from pathlib import Path
import struct

from probe_frozen_null_next_frame_hook import isolate_scale, load_rows
from solve_descendant_reduced_null_module import PRIME, field
from verify_descendant_prolongation_certificate import sha


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("binary",type=Path)
    p.add_argument("metadata",type=Path)
    a=p.parse_args()
    files,L,h,m=load_rows(a.results)
    gamma=json.loads(files["gamma"].read_bytes())["gamma_columns"]
    N=len(L)
    ht=[s ^ gamma[v][0][0] for v,s,_,_ in L]
    assert len(L)==144 and PRIME==65537
    metric=json.loads(files["metric"].read_bytes())
    m=isolate_scale(m,metric["h_component_labels"],16*N)
    assert any(r and set(r)=={16*N} for r in m)
    assert all(16*N not in r or len(r)==1 for r in m)
    data=[]
    for n,r in enumerate(h+m):
        if not r or 16*N in r:
            continue
        t={c//N ^ ht[c%N] for c in r}
        assert len(t)==1
        entries=[(c//N,c%N,field(v)) for c,v in sorted(r.items())]
        assert all(v for _,_,v in entries)
        data.append((n,t.pop(),entries))
    data.sort(key=lambda rec:(len(rec[2]),rec[0]))
    with a.binary.open("wb") as f:
        f.write(b"FKNULF01")
        f.write(struct.pack("<III",N,len(data),PRIME))
        f.write(bytes(ht))
        for n,t,r in data:
            f.write(struct.pack("<III",n,t,len(r)))
            for d,s,c in r:
                f.write(struct.pack("<BBI",d,s,c))
    metadata={
        "schema":"11d-frozen-null-next-frame-fock-input-v2",
        "binary_sha256":sha(a.binary),
        "input_sha256":{k:sha(f) for k,f in files.items()},
        "rows":len(data),"frame_tags":ht,
        "frame_basis_labels":L,
        "scale_excluded_by_literal_metric":True,
        "arithmetic":"65,537; i as 256 or -256; exact dyadic denominators",
    }
    a.metadata.write_text(json.dumps(metadata,indent=2)+"\n")
    print({"rows":len(data),"entries":sum(len(r) for _,_,r in data),"sha256":metadata["binary_sha256"]})


if __name__=="__main__":
    main()
