#!/usr/bin/env python3
"""Independent direct-Chevalley all-charge stream canaries for two h14 sources."""

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx19-idx31-stream-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(index, version):
    receipt = BASE / f"actual-image-curvature-fourform-grade10-h14-idx{index}-full-output-stream-v{version}.json"
    data = json.loads(receipt.read_text())
    assert data["passed"] and data["source_index"] == index
    unit = ROOT / data["unit_payload"]
    assert sha(unit) == data["unit_payload_sha256"]
    blob = unit.read_bytes()
    assert blob[:8] == b"P06F14O1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == data["unit_support"] and len(blob) == 12 + count * 12
    assert data["entries"][0]["input"] == 0
    assert dict(data["entries"][0]["right_q"]) == right_q.right_charge_input(0) == {32768: -1}
    reverse = [(296, 660)]
    subtotal = hits = 0
    mutation = None
    mut = data["one_record_doubling_mutation"]
    for n in range(count):
        mask, coefficient = struct.unpack_from("<Iq", blob, 12 + n * 12)
        action, state = fock.direct_term_action(mask, 32768)
        if state == 296 and action:
            subtotal += coefficient * action
            hits += 1
            if mask == mut["mask"]:
                assert coefficient == mut["original_coefficient"]
                mutation = -660 * coefficient * action
    value = -660 * subtotal
    assert value == dict(data["entries"][0]["largest_output_cells"])[296]
    assert mutation == mut["first_delta_cell"][1]
    assert mut["first_delta_cell"][0] == 296
    return {"source_index": index, "receipt_sha256": sha(receipt),
            "unit_sha256": sha(unit), "unit_support": count,
            "direct_chevalley_hits": hits, "right_q": [[32768, -1]],
            "reverse_pbw": reverse, "literal_row": [0, 296, value],
            "one_record_doubling_delta": mutation,
            "all_charge_histogram": data["entries"][0]["absolute_charge_histogram"],
            "all_output_nonzero": data["entries"][0]["all_output_nonzero"]}


def main():
    assert not OUT.exists()
    rows = [check(19, 1), check(31, 2)]
    assert [row["literal_row"][-1] for row in rows] == [64880640, -2703360]
    assert [row["direct_chevalley_hits"] for row in rows] == [495, 65]
    report = {"schema": "p06-grade10-h14-idx19-idx31-stream-independent-v1",
              "passed": True, "rows": rows,
              "input_sha256": {str(fock.PBW.relative_to(ROOT)): sha(fock.PBW)},
              "scope": "Two source channels, one full-PBW literal row each, direct Chevalley action on every saved unit word, all-charge producer histograms bound, and active one-record mutations. Other outputs, selected11 rank, ambient corrections and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
