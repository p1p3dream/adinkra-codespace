#!/usr/bin/env python3
"""Exact active-derivative isolation in the lowest boosted frame block."""

import argparse
import json
from pathlib import Path
import struct

import numpy as np

from solve_descendant_prolongations import Q, add, axpy
from verify_descendant_prolongation_certificate import sha


def hook_rows(path, ordinals, derivatives=16):
    assert derivatives in (16,32)
    raw = path.read_bytes()
    assert raw[:8] == b"FKGRDV01"
    nx, ny, v, spin, h, words, ne, npbw = struct.unpack_from("<8I",raw,8)
    assert (nx,ny,v,spin,h,words)==(605,5082,11,32,320,507)
    size = (nx+ny)*spin+1
    index = np.frombuffer(raw,dtype="<u4",count=size,offset=40)
    data = np.frombuffer(raw,dtype="<i4",count=2*ne,offset=40+4*size).reshape(-1,2)
    assert index[-1]==len(data)
    rows = [{} for _ in range(nx+ny)]
    # The fixture strips a fixed nonzero normalization on each hook.
    # The Clifford reduction sets raw derivative labels 16 .. 31 to zero.
    src = {s:i for i,s in enumerate(ordinals)}
    for i,row in enumerate(rows):
        for d in range(derivatives):
            u = 32*i+d
            for k,c in data[index[u]:index[u+1]]:
                if k in src:
                    add(row,16*d+src[k],int(c))
    return rows,nx


def pivot_space(rows):
    # Track exact original row operations, so the certificate can be
    # replayed solely from raw hook terms, without trusting a rank solver.
    pivots = {}
    for i, original in enumerate(rows):
        row = dict(original)
        witness = {i:Q(1)}
        while row:
            j = min(row)
            if j not in pivots:
                scale = Q(1,row[j])
                pivots[j] = ({k:v*scale for k,v in row.items()},
                             {k:v*scale for k,v in witness.items()})
                break
            c = row[j]
            prior, trail = pivots[j]
            axpy(row,prior,-c)
            axpy(witness,trail,-c)
    return pivots


def unit_witness(col,pivots):
    row, witness = {col:Q(1)}, {}
    while row:
        j = min(row)
        if j not in pivots:
            return None
        c = row[j]
        pivot, trail = pivots[j]
        axpy(row,pivot,-c)
        axpy(witness,trail,c)
    return witness


def replay(rows, witnesses, ordinals):
    assert len(witnesses)==16
    for i,w in enumerate(witnesses):
        assert w["source_ordinal"]==ordinals[i]
        d=w["left_active_D"]
        assert 0<=d<16
        reconstructed={}
        for j,n,q in w["rows"]:
            axpy(reconstructed,rows[j],Q(n,q))
        assert reconstructed=={16*d+i:Q(1)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--replay",action="store_true")
    a=p.parse_args()
    root=a.results
    geo = root/"physical-dual-typed-first-local-gauge-20261119"
    files={
        "hook_operands":geo/"hook-full-operands.bin",
        "hook_rank_receipt":geo/"dual-typed-first-local-kernel-receipt.json",
        "gamma":root/"physical-fk-unchanged-descendant-prolongation-20261119"
                    /"global-translation-20261119.json",
        "null_derivatives":root/"physical-fk-pure-primitive-source-20261119"
                               /"null-clifford-section-complete-fixture.json",
    }
    digests={k:sha(v) for k,v in files.items()}
    hrec=json.loads(files["hook_rank_receipt"].read_bytes())
    assert hrec["full_device_input_sha256"]==digests["hook_operands"]
    g=json.loads(files["gamma"].read_bytes())["gamma_columns"]
    cl=json.loads(files["null_derivatives"].read_bytes())
    assert g==cl["gamma_columns"]
    b=cl["D_bracket_imaginary_coefficients"]
    assert all(b[a][d]==2*int(a==d and a<16) for a in range(32) for d in range(32))
    boost=[]
    for s in range(32):
        k,x=g[1][s]
        t,y=g[0][k]
        assert t==s
        boost.append(x*y)
    for s,(t,x) in enumerate(cl["C_inverse_columns"]):
        assert x in (-1,1) and boost[t]==-boost[s]
    ordinals=[s for s in range(32) if boost[s]==1]
    assert len(ordinals)==16

    # The fundamental basis has H^0=-Gamma0 Gamma1 H^1. Charge transport
    # reverses the sign of its boost matrix, giving H^0=+H^1 in the
    # selected dual spinor coordinates. This is the raised weight -2
    # covector e^0-e^1. The dual spinor weight is -1 on these ordinals.
    rows,nx = hook_rows(files["hook_operands"],ordinals)
    if a.replay:
        receipt=json.loads(a.output.read_bytes())
        assert receipt["input_sha256"]==digests
        replay(rows,receipt["isolated_derivatives"],ordinals)
        print(json.dumps({"certificates_replayed":16,"rows_from_pinned_hook_operands":len(rows),
                          "rank_claim_not_needed_for_replay":True}))
        return
    p2=pivot_space(rows[:nx])
    pivots=pivot_space(rows)
    assert len(p2)==37 and len(pivots)==247
    witnesses=[]
    for i,s in enumerate(ordinals):
        for d in range(16):
            w=unit_witness(16*d+i,pivots)
            if w:
                witnesses.append({"source_ordinal":s,"left_active_D":d,
                                  "rows":[[k,v.numerator,v.denominator]
                                           for k,v in sorted(w.items())]})
                break
        else:
            raise AssertionError(f"source ordinal {s} not separated")
    replay(rows,witnesses,ordinals)
    receipt={"schema":"11d-frozen-null-lowest-frame-hook-left-inverse-v1",
             "input_sha256":digests,"reference_null_momentum":[1,1]+[0]*9,
             "lowest_frame_basis_ordinals":ordinals,
             "active_derivative_square":"i",
             "coefficient_space_rows":{"X2":nx,"X5":len(rows)-nx,"registers":256},
             "coefficient_space_rank":{"X2_only":len(p2),"joint":len(pivots)},
             "isolated_derivatives":witnesses,
             "scope":"Every lowest boosted H component is killed by a unit active derivative if the two literal hooks vanish. This is independent of a covariant gauge-parameter presentation."}
    a.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({"certified_isolated_derivatives":len(witnesses),
                      "witness_sizes":[len(v["rows"]) for v in witnesses],
                      "coefficient_space_rank":receipt["coefficient_space_rank"]}))


if __name__=="__main__":
    main()
