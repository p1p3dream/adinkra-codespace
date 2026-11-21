#!/usr/bin/env python3
"""Certify joint rank using cubic rows only on the modular leading kernel."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import PRIMES, load_shard
from recover_hook_leading_candidate_relations import inverse, solve
from verify_hook_gaussian_minor import determinant


def cubic_columns(roots, leading_roots, support, slot, exported):
    result, evidence = {}, {}
    for root in roots:
        for path in sorted(root.glob("cubic-g*-w*.json")):
            j = json.loads(path.read_bytes())
            if not support.intersection(j["ordinals"]):
                continue
            j, rows = load_shard(path, "cubic", physical_x5=True)
            assert j["word_start"] == 0 and j["word_end_exclusive"] == j["word_count_total"]
            assert j["physical_x5_readout_sha256"] == exported["physical_x5_readout_sha256"]
            leading = [p for root in leading_roots
                       for p in root.glob(f'leading-g{j["group"]:02}-w00000-*.json')]
            assert len(leading) == 1
            lead_path = leading[0]
            lead, _ = load_shard(lead_path, "leading", physical_x5=True)
            exported_shard = exported["source_shards"][f'leading:{j["group"]}:0']
            assert hashlib.sha256(lead_path.read_bytes()).hexdigest() == exported_shard["report_sha256"]
            assert lead["rows_sha256"] == exported_shard["rows_sha256"]
            identity = ("group", "ordinals", "source_group_sha256", "source_pbw_plan_sha256",
                        "source_sha256_by_lane", "word_start", "word_end_exclusive",
                        "word_count_total", "raw_terms_by_lane", "physical_x5_readout_sha256")
            assert all(j[key] == lead[key] for key in identity)
            for lane, ordinal in enumerate(j["ordinals"]):
                if ordinal in support:
                    assert ordinal not in result
                    result[ordinal] = rows[slot, lane].astype(np.int64)
                    evidence[ordinal] = {"group":j["group"],"rows_sha256":j["rows_sha256"],
                                         "source_sha256":j["source_sha256_by_lane"][lane],
                                         "plan_sha256":j["plan_sha256"],
                                         "report_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                                         "matched_leading_export_shard":exported_shard}
    if result.keys() != support:
        raise RuntimeError(f"missing authenticated cubic data for support {support-result.keys()}")
    assert len({v["plan_sha256"] for v in evidence.values()}) == 1
    return result, evidence


def residual_rank(residual, p):
    source = residual.copy()
    rows, cols, phases = source.shape
    rank, indices, ordinals = 0, np.arange(rows), []
    for c in range(cols):
        possible = np.flatnonzero(source[rank:,c].any(axis=1))
        if not len(possible):
            continue
        new = rank + int(possible[0])
        if rank != new:
            source[[rank,new]] = source[[new,rank]]
            indices[[rank,new]] = indices[[new,rank]]
        z, w = inverse(tuple(map(int,source[rank,c])),p)
        x, y = source[rank,c:,0].copy(),source[rank,c:,1].copy()
        source[rank,c:,0] = (x*z-y*w)%p
        source[rank,c:,1] = (x*w+y*z)%p
        a, b = source[rank+1:,c,0,None].copy(),source[rank+1:,c,1,None].copy()
        x, y = source[rank,c:,0],source[rank,c:,1]
        source[rank+1:,c:,0] = (source[rank+1:,c:,0]-a*x+b*y)%p
        source[rank+1:,c:,1] = (source[rank+1:,c:,1]-a*y-b*x)%p
        ordinals.append(c)
        rank += 1
    rows = indices[:rank].tolist()
    original = [[tuple(map(int,residual[i,j])) for j in ordinals] for i in rows]
    det = determinant(original,p)
    assert any(det)
    return rank, rows, ordinals, det


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("leading_matrix",type=Path)
    a.add_argument("leading_minor",type=Path)
    a.add_argument("leading_export",type=Path)
    a.add_argument("cubic_roots",nargs="+",type=Path)
    a.add_argument("--leading-roots",nargs="+",type=Path,required=True)
    ns = a.parse_args()
    present = json.loads(ns.leading_export.read_bytes())
    matrix_digest = hashlib.sha256(ns.leading_matrix.read_bytes()).hexdigest()
    assert present["matrix_sha256"] == matrix_digest
    p, rows, leading_rank, basis = solve(ns.leading_matrix, ns.leading_minor)
    assert p == present["prime"]
    support = set().union(*(set(x) for x in basis.values()))
    assert support
    cubics, proofs = cubic_columns(ns.cubic_roots,ns.leading_roots,support,PRIMES.index(p),present)
    residuals = []
    for combo in basis.values():
        y = np.zeros_like(next(iter(cubics.values())))
        for index,(a,b) in combo.items():
            re,im = cubics[index].T
            y[:,0]=(y[:,0]+a*re-b*im)%p
            y[:,1]=(y[:,1]+a*im+b*re)%p
        residuals.append(y)
    array = np.array(residuals).transpose(1,0,2)
    rank, minor_rows, minor_cols, det = residual_rank(array,p)
    total = leading_rank+rank
    print(json.dumps({"schema":"physical-x5-joint-rank-from-cubic-leading-kernel-v1",
        "prime":p, "leading_rows_checked_on_full_kernel":rows,"leading_rank":leading_rank,
        "leading_modular_kernel_vectors":basis,"leading_matrix_sha256":matrix_digest,
        "cubic_support":sorted(support),"cubic_shards":proofs,
        "cubic_kernel_restriction_rank":rank,"cubic_residual_minor_rows":minor_rows,
        "cubic_residual_minor_kernel_cols":minor_cols,"cubic_residual_minor_det_mod_prime":det,
        "joint_rank_lower_bound":total,"columns":len(present["columns"]),
        "joint_kernel_zero_for_exported_columns":total==len(present["columns"])},indent=2))


if __name__ == "__main__":
    main()
