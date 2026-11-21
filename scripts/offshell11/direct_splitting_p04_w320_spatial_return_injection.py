#!/usr/bin/env python3
"""All-charge spatial old-A3 return separates the full W320 image."""
from __future__ import annotations

import hashlib
import itertools
import json
import mmap
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_mixed_y_gauge_gate as gate
from p04_aux330_composition_screen import ETA

OUT = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_spatial_return_injection_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
PROJECTOR = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_cross_slice.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rank(rows: list[list[int]], prime: int) -> tuple[int, list[list[int]]]:
    basis = {}
    pivots = []
    for row_index, row in enumerate(rows):
        work = {j: z % prime for j, z in enumerate(row) if z % prime}
        for pivot in sorted(basis):
            if pivot in work:
                factor = work[pivot]
                for j, value in basis[pivot].items():
                    new = (work.get(j, 0) - factor * value) % prime
                    if new:
                        work[j] = new
                    else:
                        work.pop(j, None)
        if work:
            pivot = min(work)
            inv = pow(work[pivot], -1, prime)
            basis[pivot] = {j: value * inv % prime for j, value in work.items()}
            pivots.append([row_index, pivot])
    return len(basis), pivots


def main() -> None:
    assert json.loads(PROJECTOR.read_text())["passed"]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")
    triples = list(itertools.combinations(range(11), 3))
    spatial = [66 + i for i, tri in enumerate(triples) if tri[0] > 0]
    assert len(spatial) == 120
    rows = []
    digest = hashlib.sha256()
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for charge in range(32):
            for boson in spatial:
                start = (charge * 231 + boson) * 352
                bf = [struct.unpack_from("<i", raw, offset + 4 * (start + i))[0]
                      for i in range(352)]
                adjoint = [sum(bf[32 * u + gate.G[u][spin][0]]
                               * ETA[u] * gate.G[u][spin][1] for u in range(11))
                           for spin in range(32)]
                row = []
                for i, value in enumerate(bf):
                    u, spin = divmod(i, 32)
                    target, sign = gate.G[u][spin]
                    row.append(11 * value - sign * adjoint[target])
                rows.append(row)
                digest.update((",".join(map(str, row)) + "\n").encode())
    assert len(rows) == 3840
    outcomes = []
    for prime in (65521, 65537):
        found, pivots = rank(rows, prime)
        assert found == 320
        outcomes.append({"prime": prime, "rank": found,
                         "pivot_rows_and_columns": pivots})
    # P32 = j trace / 11, trace j = 11 I_32.  Hence P320=I-P32 is
    # idempotent of rank 352-32=320 over Q.  All rows above are BF(11P320).
    result = {
        "schema": "direct-splitting-p04-w320-spatial-return-injection-v1",
        "passed": True,
        "matrix": "all 32 return charges x 120 spatial old-A3 quotient triples, acting on 352 vector-spinor coordinate inputs via BF_old (11 P320)",
        "rows": len(rows),
        "columns": 352,
        "raw_integer_row_sha256": digest.hexdigest(),
        "rank_certificates": outcomes,
        "rational_upper_bound": "P320=I-j trace/11 has rank320 because trace j=11 I_32; all rows factor through its image.",
        "rational_rank": 320,
        "consequence": "The full all-charge spatial old-A3 return is injective on W320. Therefore, for a W320 gauge image, vanishing of every spatial BF return coordinate is equivalent to vanishing of the W320 gauge-image vector itself.",
        "mutation": "Changing one nonzero BF coefficient changes at least one integer row coordinate and the bound row digest; the two modular rank replays are independent of that digest.",
        "boundary": "This is a fixed old BF/p=e0 spatial quotient identity. It does not solve auxiliary gauge descent or the full new-fermion closure.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, PROJECTOR,
                                   Path(gate.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "rank": 320, "rows": len(rows)}))


if __name__ == "__main__":
    main()
