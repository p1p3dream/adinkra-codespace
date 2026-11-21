#!/usr/bin/env python3
"""Join authenticated full or complete selected cubic shards and certify their ranks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from audit_canonical_primal_prefix_rank import check_all, rowminor
from select_canonical_leading_pairs import eliminate
from verify_canonical_77_projected_certificate import prime_determinant
from verify_canonical_projected_merged_cubic import TRIPLES, check_reciprocal, projection_support
from verify_canonical_resident_cubic import PLAN, PRIMES, ROWS, load, require


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def terminal_source(ref, record, manifest, cols):
    require(ref["state"] == "succeeded" and ref["event"] == "terminal" and
            sorted(v["prime"] for v in ref["result"]) == sorted(PRIMES), "independent source is not complete")
    for f in ref["result"]:
        require(f["passed"] and f["manifest_sha256"] == manifest and
                f["job"]["group_index"] == record["group"] and
                f["completed_words"] == f["total_words"] == record["word_count_total"] and
                [v["global_ordinal"] for v in f["artifacts"]] == cols and
                f["source_group_sha256"] == record["source_group_sha256"] and
                f["pbw_plan_sha256"] == record["source_pbw_plan_sha256"], "source is not pinned to the terminal")
        if record.get("source_transcript_scope") != "projected-active-words":
            require(f["source_terms_sha256"] == record["source_sha256_by_lane"] and
                    f["raw_terms_per_column"] == record["raw_terms_by_lane"], "literal source transcript differs")
        else:
            require(all(0 <= n <= m for n,m in zip(record["raw_terms_by_lane"],
                                                   f["raw_terms_per_column"],strict=True)),
                    "pruned raw term counts exceed full source")


def routed_records(args, inventory):
    settings = (args.routed_selection, args.routed_seal, args.routed_manifest)
    if not any(settings):
        return None
    require(all(settings), "incomplete independent routed source seal")
    sel, proof, man = (json.loads(p.read_bytes()) for p in settings)
    require(digest(args.routed_seal) == "17a6fb2e11ca48bf5f7ec9b0c85795713884798caced8f8021a59967a9492754"
            and proof["selection_sha256"] == digest(args.routed_selection)
            and proof["manifest_sha256"] == digest(args.routed_manifest)
            and proof["source_columns"] == 77
            and proof["exact_zero_joint_kernel_proved"], "routed source archive is not pinned")
    routed_inv = {a["group_index"]:a["global_ordinals"] for a in man["jobs"] if a["prime_index"] == 0}
    require(routed_inv == inventory, "routed and canonical source inventories differ")
    return {a["group"]:a for a in sel["leading"]}, proof["readout_sha256"]


def routed_source(path, ref, record, routed):
    require(routed is not None and record["group"] not in range(10,18), "routed source mode not allowed")
    rows, readout = routed
    manifest = rows[record["group"]]
    require(manifest["report_sha256"] == digest(path) and manifest["rows_sha256"] == ref["rows_sha256"]
            and ref["schema"] == "11d-primal-physical-x5-highest-leading-pbw-sketch-shard-v1"
            and ref["physical_x5_readout_sha256"] == readout
            and ref["word_start"] == 0 and ref["word_end_exclusive"] == ref["next_word"] == ref["word_count_total"],
            "routed report is not its complete sealed source")
    for key in ("group","ordinals","source_group_sha256","source_pbw_plan_sha256","word_count_total"):
        require(ref[key] == record[key], f"routed source mismatch: {key}")
    if record.get("source_transcript_scope") == "projected-active-words":
        require(all(0 <= x <= y for x,y in zip(record["raw_terms_by_lane"],ref["raw_terms_by_lane"],strict=True)),
                "pruned source count exceeds routed source")
    else:
        require(record["source_sha256_by_lane"] == ref["source_sha256_by_lane"] and
                record["raw_terms_by_lane"] == ref["raw_terms_by_lane"], "routed source transcript differs")


def rank(data, p, cols, literal_rows):
    piv, picks = eliminate(data, p)
    minor_rows = data[picks]
    det, kernel = rowminor(minor_rows, piv, p)
    require(len(kernel) == len(cols)-len(piv), "right kernel dimension differs")
    check_all(data, kernel, p)
    small = minor_rows[:,piv].tolist()

    def norm(cells):
        re = [[v[0] for v in row] for row in cells]
        im = [[v[1] for v in row] for row in cells]
        a = [r+[-x%p for x in y] for r,y in zip(re,im,strict=True)]
        a += [y+r for r,y in zip(re,im,strict=True)]
        return prime_determinant(a,p)

    n = norm(small)
    require(n == sum(v*v for v in det)%p and n != 0, "independent minor norm differs")
    require(len(small) < 2 or not norm([*small[:-1],small[0]]), "duplicate pivot was not singular")
    return {"rank":len(piv), "pivot_ordinals":[cols[i] for i in piv],
            "literal_pivot_rows":[int(literal_rows[i]) for i in picks],
            "gaussian_minor":det, "minor_norm":n, "right_kernel":kernel,
            "matrix_sha256":sha256(data.tobytes()).hexdigest()}


def certify(args):
    m = json.loads(args.manifest.read_bytes())
    inv = {j["group_index"]:j["global_ordinals"] for j in m["jobs"] if j["prime_index"] == 0}
    require(sorted(inv) == list(range(44)) and sum((inv[g] for g in inv),[]) == list(range(77)),
            "wrong literal 77-column inventory")
    independent_routed = routed_records(args, inv)
    prior = json.loads(args.b5_reference.read_bytes())
    require(prior["manifest_sha256"] == m["manifest_sha256"] and
            not prior["pending_B5_replacement_groups"], "wrong corrected source manifest")
    triples = args.triples
    pairs = projection_support(triples)
    literal_rows = np.flatnonzero(np.isin((np.arange(ROWS)//64) % len(TRIPLES),triples))
    matrix, receipts = {}, {}
    for shard, terminal, ledger in args.source:
        r, b, rsha = load(shard)
        g = r["group"]
        require(g in inv and g not in receipts and r["ordinals"] == inv[g] and
                r["word_start"] == 0 and r["word_end_exclusive"] == r["next_word"] == r["word_count_total"] and
                r["schema"] == "11d-primal-weyl-cubic-pbw-sketch-shard-v1" and
                r["rows_per_column"] == ROWS and r["primes"] == PRIMES and r["plan_sha256"] == PLAN and
                r["row_layout"] == "prime-column-row-gaussian-u32-le" and
                r.get("physical_x5_readout_sha256") is None and r.get("integer_plan_input_scale",1) == 1,
                "incomplete shard or wrong canonical scope")
        ref = json.loads(terminal.read_bytes())
        if "result" in ref:
            terminal_source(ref,r,m["manifest_sha256"],inv[g])
        else:
            routed_source(terminal, ref, r, independent_routed)
        if 10 <= g <= 17:
            b5 = prior["verified_B5_replacements"][str(g)]
            require(b5["audit"]["terminal"] == ref and r["source_momentum_chart"] == "corrected-B5-10001" and
                    b5["source_binding"]["source_reciprocal_sha256"] == r["source_reciprocal_sha256"],
                    "stale B5 reciprocal path or terminal")
        a = np.frombuffer(b,dtype="<u4").reshape(3,len(inv[g]),ROWS,2)
        for i,p in enumerate(PRIMES):
            require(not np.any(a[i]>=p), "row residue outside its field")
        require(np.count_nonzero(a.any(axis=3)) == r["nonzero"], "nonzero row count differs")
        if "canonical_cubic_projection" in r:
            require(r["canonical_cubic_projection"] == triples and r["canonical_cubic_source_pairs"] == pairs and
                    r.get("canonical_cubic_block_hook") is True, "projection plan changed")
            if ledger.name != "-":
                require(r.get("source_transcript_scope") == "projected-active-words", "missing pruned scope")
                check_reciprocal(ledger, r, pairs)
            else:
                require("projected_active_word_support" not in r, "missing reciprocal ledger")
            outside = np.setdiff1d(np.arange(ROWS),literal_rows)
            require(not np.any(a[:,:,outside]), "active row outside projection")
        else:
            require(ledger.name == "-" and "projected_active_word_support" not in r,
                    "unidentified full-source projection")
        matrix[g] = a[:,:,literal_rows]
        receipts[g] = {"report_sha256":rsha,"payload_sha256":r["rows_sha256"],
                       "terminal_sha256":digest(terminal),"reciprocal_ledger_sha256":None if ledger.name=="-" else digest(ledger)}
    groups = sorted(receipts)
    cols = sum((inv[g] for g in groups),[])
    require(bool(cols), "no columns")
    by_prime = {str(p):rank(np.concatenate([matrix[g][i] for g in groups],axis=0).transpose(1,0,2).copy(),
                           p,cols,literal_rows) for i,p in enumerate(PRIMES)}
    return {"schema":"11d-canonical-merged-cubic-projected-rank-v1",
            "manifest_sha256":m["manifest_sha256"],"merged_monomial_ordinals":triples,
            "all_distinct_route_count":sum(len(set(TRIPLES[i])) for i in triples),
            "literal_row_count":len(literal_rows),"columns":cols,
            "complete_77_coverage":cols == list(range(77)),"by_prime":by_prime,
            "source_receipts":receipts,"canonical_diagnostic_only":True,"physical_F_K_claim":False}


if __name__ == "__main__":
    pa = argparse.ArgumentParser(description=__doc__)
    pa.add_argument("output",type=Path)
    pa.add_argument("manifest",type=Path)
    pa.add_argument("b5_reference",type=Path)
    pa.add_argument("--triples",type=int,nargs="+",required=True)
    pa.add_argument("--source",type=Path,nargs=3,action="append",required=True)
    pa.add_argument("--routed-selection",type=Path)
    pa.add_argument("--routed-seal",type=Path)
    pa.add_argument("--routed-manifest",type=Path)
    ns = pa.parse_args()
    with ns.output.open("x",encoding="utf-8") as out:
        json.dump(certify(ns),out,indent=2,sort_keys=True)
        out.write("\n")
