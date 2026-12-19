#!/usr/bin/env python3
"""Row-oriented replay of the complete modular j0..4 correction matrix."""

from hashlib import sha256
import json
from pathlib import Path
import struct

from direct_splitting_fourform330_theta12_k5_mod_j4_independent_rank import row_rank

DIR = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    matrix = DIR / "theta12_full_j4_mod_matrix.bin"
    gate = DIR / "theta12_full_j4_mod_gate.json"
    raw = matrix.read_bytes()
    assert raw[:8] == b"J4MOD001"
    prime, count, rows = struct.unpack_from("<3I", raw, 8)
    assert (prime,count,rows)==(65521,434,748)
    assert len(raw)==20+count*rows*2
    columns = [struct.unpack_from("<748H",raw,20+i*1496) for i in range(count)]
    primary = json.loads(gate.read_text())
    trace = []
    for n in (249,283,330,377,432):
        trace.append({"columns":n,"rank":row_rank(columns[:n]),
                      "plus_first_rank":row_rank(columns[:n]+columns[432:433]),
                      "plus_both_rank":row_rank(columns[:n]+columns[432:434])})
    assert [entry["rank"] for entry in trace]==[245,279,297,331,348]
    assert [entry["plus_first_rank"] for entry in trace]==[246,280,298,332,349]
    assert [entry["plus_both_rank"] for entry in trace]==[247,281,299,333,350]
    assert row_rank([col[:392] for col in columns[:249]])==185
    assert primary["full_rank"]==348 and primary["plus_both_defects_rank"]==350
    receipt={"schema":"theta12_full_j4_mod_row_rank_audit_v1","passed":True,
             "prime":prime,"target_real_rows":rows,"trace":trace,
             "lower_j0123_rank":185,"source_matrix_sha256":sha(matrix),
             "primary_receipt_sha256":sha(gate),
             "boundary":"Independent row-oriented modular rank audit. No exact rational membership or first-lift conclusion."}
    out=DIR/"theta12_full_j4_mod_row_rank_audit.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
