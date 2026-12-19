#!/usr/bin/env python3
"""Replay the complete G1/G5 descent minors from physical raw-shard bytes."""

import argparse
import json
from pathlib import Path

from certify_physical_x5_joint_block_minor import (
    PLAN_ROWS, PRIMES, READOUT, determinant, digest, mul, packed_entry,
    read_json, require, sparse_matrix,
)
from verify_physical_x5_full_joint_raw_minor import collect


def inside_row(row, kind, degrees):
    return 0 <= row < PLAN_ROWS[kind] and row // (PLAN_ROWS[kind] // 6) in degrees


def verify_case(p, degrees, q, groups, data, shards):
    require(q["joint_rank_lower_bound"] == 77 and q["vector_zero_momenta"] is None,
            "not an unrestricted rank-77 case")
    piv = q["leading_minor_columns"]
    lr = q["leading_minor_rows"]
    cr = q["cubic_minor_rows"]
    require(len(lr) == len(piv) == q["leading_modular_rank"], "bad leading minor dimensions")
    require(len(set(piv)) == len(piv) and set(piv) <= set(range(77)), "bad leading pivot columns")
    require(len(set(lr)) == len(lr) and all(inside_row(r,"leading",degrees) for r in lr),
            "leading minor reads another source degree")
    require(len(set(cr)) == len(cr) and all(inside_row(r,"cubic",degrees) for r in cr),
            "cubic minor reads another source degree")
    free = sorted(set(range(77)) - set(piv))
    require(len(cr) == len(free), "minor does not fill the original 77-dimensional domain")

    K = []
    for col in q["cubic_projected_input_vectors"]:
        k = {}
        for j, a, b in col:
            require(j not in k and 0 <= j < 77 and 0 <= a < p and 0 <= b < p and (a or b),
                    "malformed sparse coordinate vector")
            k[j] = (a,b)
        K.append(k)
    require(len(K) == len(free), "incomplete complement")

    def row_at(kind,j,row):
        return packed_entry(data[kind,groups[j]][p,j],row,p)

    def applied(kind,row,k):
        a = b = 0
        for j,z in k.items():
            x,y = mul(row_at(kind,j,row),z,p)
            a = (a + x) % p
            b = (b + y) % p
        return a,b

    L = [[row_at("leading",j,r) for j in piv] for r in lr]
    zero = all(applied("leading",r,k) == (0,0) for r in lr for k in K)
    require(zero, "complement does not annihilate the actual selected leading rows")
    U = [[k.get(j,(0,0)) for k in K] for j in free]
    C = [[applied("cubic",r,k) for k in K] for r in cr]
    dl,du,dc = (determinant(block,p) for block in (L,U,C))
    require(any(dl) and any(du) and any(dc), "singular actual-row witness")
    require(list(dl) == q["leading_minor_det"] and list(dc) == q["cubic_minor_det"],
            "claimed block determinant differs from raw replay")
    a,b = du
    norm = pow((a*a+b*b) % p,-1,p)
    direct = mul(mul(dl,dc,p),(a*norm%p,-b*norm%p),p)
    support = sorted({j for k in K for j in k})
    use = sorted({groups[j] for j in support})
    omitted = sorted(j for j in range(77) if ("cubic",groups[j]) not in data)

    # If raw cubic entries happen to be absent on columns outside support,
    # the determinant identity still holds for every completion of them:
    # the basis change [e_P | K] needs no such entries in C K.
    require(not set(omitted).intersection(support), "unknown cubic data in physical residual block")
    return {
        "degrees":degrees,"original_domain_columns":77,
        "selected_leading_rows":lr,"selected_cubic_rows":cr,
        "permuted_input_column_order":piv+free,
        "complement_det":list(du),"leading_det":list(dl),"cubic_residual_det":list(dc),
        "joint_raw_minor_det_in_permuted_order":list(direct),
        "leading_block":sparse_matrix(L),"cubic_projected_block":sparse_matrix(C),
        "cubic_input_basis":q["cubic_projected_input_vectors"],
        "cubic_input_support_columns":support,"untouched_missing_cubic_columns":omitted,
        "used_cubic_artifact_digests":[[i,*shards["cubic",i]] for i in use],
    }


def check(root, witness, extra):
    manifest = root/"p3-production-manifest.json"
    groups,data,shards = collect(root,read_json(manifest),extra)
    answer = []
    for p in PRIMES:
        (f,) = [f for f in witness["fields"] if f["prime"] == p]
        cases=[]
        for degrees in [[1],[5],[2,5]]:
            (q,) = [q for q in f["cases"] if q["gauge_source_degrees"] == degrees
                    and q["vector_zero_momenta"] is None]
            cases.append(verify_case(p,degrees,q,groups,data,shards))
        answer.append({"prime":p,"cases":cases})
    return {
        "schema":"11d-physical-x5-source-descent-raw-joint-minor-v1",
        "readout_sha256":READOUT,
        "manifest_sha256":digest(manifest.read_bytes()),
        "selection_sha256":digest((root/"selection.json").read_bytes()),
        "leading_artifact_digests":[[g,*v] for (k,g),v in sorted(shards.items()) if k=="leading"],
        "fields":answer,"rank":77,
        "scope":"Characteristic-zero exclusion for the fixed 77-column family with the indicated source gauge and the certified post-hook X5 necessity.",
    }


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("rank_witness",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--extra-cubic",type=Path,nargs="*",default=[])
    a=ap.parse_args()
    r=check(a.archive.resolve(),read_json(a.rank_witness),[p.resolve() for p in a.extra_cubic])
    with a.output.open("x") as out:
        json.dump(r,out,separators=(",",":"),sort_keys=True)
        out.write("\n")
    for f in r["fields"]:
        for c in f["cases"]:
            print(f["prime"],c["degrees"],c["joint_raw_minor_det_in_permuted_order"])
