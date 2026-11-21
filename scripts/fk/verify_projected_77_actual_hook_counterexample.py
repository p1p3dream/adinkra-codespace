#!/usr/bin/env python3
"""Check the known physical-hook false positive inside the final projected 77 matrix."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

from verify_canonical_77_projected_certificate import COLS, FIELDS, LITERAL_ROWS


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run(archive, reference):
    rank = archive/"rank-replayed.json"
    old = reference/"canonical-line.json"
    comparison = reference/"verified-false-positive.json"
    a, coeff, compare = (read(x) for x in (rank, old, comparison))
    assert a["covered_ordinals"]==list(range(COLS)) and a["exact_zero_canonical_joint_kernel"]
    assert a["manifest_sha256"]==coeff["manifest_sha256"]
    assert a["exact_momentum_pair_projection"]==[0,1,20]
    assert compare["sha256"]["diagnostic"]==digest(old)
    assert compare["all_six_exact_source_digests_equal"]
    assert compare["actual_hook_scalar_gauge_residuals"]=="zero in both full hooks"
    c={int(k):int(v) for k,v in coeff["coefficients"].items()}
    assert c=={1:8,2:-4,15:-1,16:1,17:1,18:-1}
    for j in c:
        old_group=coeff["source_evidence"][str(j)]
        new_group=a["groups"][str(old_group["group"])]
        assert new_group["source_sha256"]==[old_group["source_hash"]]
        assert new_group["checkpoint_sha256"]==old_group["checkpoint_sha256"]
    ids=[r for r in range(LITERAL_ROWS) if (r//64)%66 in (0,1,20)]
    fields={}
    for p in FIELDS:
        path=archive/"matrices"/f"p{p}.rows"
        assert digest(path)==a["rank_checks"][str(p)]["selected_matrix_sha256"]
        blob=path.read_bytes()
        by_gauge=[[] for _ in range(6)]
        for k,r in enumerate(ids):
            v=[0,0]
            for j,d in c.items():
                x,y=struct.unpack_from("<II",blob,8*(k*COLS+j))
                v[0]+=d*x
                v[1]+=d*y
            v=[x%p for x in v]
            if any(v):
                by_gauge[r//4224].append({"row":r,"residue":v})
        counts=list(map(len,by_gauge))
        assert counts==[64,128,0,64,128,128]
        assert by_gauge[5][0]==coeff["fields"][str(p)]["leading"]["5"]["first_witness"]
        fields[str(p)]={"nonzero_projected_rows_by_gauge_index":counts,
                        "G5_projected_witness":by_gauge[5][0]}
    return dict(
        schema="11d-canonical-projected-77-actual-hook-counterexample-v1",
        original_line_coefficients=c, source_and_checkpoint_hashes_equal=True,
        actual_scalar_preserving_hook_residuals="zero in both complete actual hooks",
        final_projected_canonical_residuals=fields,
        rank_sha256=digest(rank), former_full_leading_line_sha256=digest(old),
        actual_hook_binding_sha256=digest(comparison),
        scope="The final projected canonical rank excludes a genuine scalar-preserving actual-hook line, not a verified physical curvature survivor.",
    )


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("archive",type=Path)
    arg.add_argument("reference",type=Path)
    arg.add_argument("output",type=Path)
    z=arg.parse_args()
    z.output.write_text(json.dumps(run(z.archive,z.reference),indent=2,sort_keys=True)+"\n")
