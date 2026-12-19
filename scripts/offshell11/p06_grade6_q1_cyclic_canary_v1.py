#!/usr/bin/env python3
"""Exact first grade-six primitive cyclic payload and grade-eight bridge canary."""

import hashlib
import json
import struct
from pathlib import Path

from p06_grade18_hook_highest_seeds import coefficient
from p06_grade12_cyclic_generic import to_cuda
from p06_grade8_source_manifest_independent_v1 import cyclic_direct

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-complete18-highest-manifest-v1.json"
G8_MANIFEST = P06 / "actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-q1-theta8-00100-cyclic-canary-v1.json"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade6-q1-theta8-00100-longitudinal-v1.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    rows = [struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n)]
    assert rows == sorted(rows)
    return dict(rows)


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    older = json.loads(G8_MANIFEST.read_text())
    assert manifest["passed"] and older["passed"]
    item = next(x for x in manifest["entries"] if (x["theta"], x["irrep"]) == (8, "00100"))
    g8_item = next(x for x in older["entries"] if (x["theta"], x["irrep"]) == (10, "00100"))
    highest = ROOT / item["payload"]
    old_highest = ROOT / g8_item["highest_payload"]
    assert sha(highest) == item["payload_sha256"]
    assert sha(old_highest) == g8_item["highest_payload_sha256"]
    source = sparse(highest, b"P06G06H1")
    g8 = sparse(old_highest, b"P06G08H1")
    wedged = {mask: coefficient(mask, source, 1) for mask in g8}
    assert all(wedged[mask] == 4*value for mask, value in g8.items())
    assert len(source) == 728 and len(g8) == 2002
    cyclic, phase = to_cuda(source, 8)
    independent, independent_phase = cyclic_direct(source, 8)
    assert phase == independent_phase == [-1] and cyclic == independent
    assert len(cyclic) == len(source)
    PAYLOAD.write_bytes(b"P06PSGH1" + struct.pack("<I", len(cyclic)) +
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(cyclic.items())))
    report = {"schema": "p06-grade6-q1-theta8-00100-cyclic-canary-v1",
              "passed": True, "q": 1, "theta": 8, "irrep": "00100",
              "highest_terms": len(source), "cyclic_terms": len(cyclic),
              "cyclic_phase": phase, "cyclic_absolute_sum": sum(map(abs, cyclic.values())),
              "grade8_wedge_relation": "Omega wedge grade6_q1 = 4 grade8_q1 at positive highest weight",
              "payload": str(PAYLOAD.relative_to(ROOT)),
              "payload_sha256": sha(PAYLOAD), "payload_bytes": PAYLOAD.stat().st_size,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (MANIFEST, G8_MANIFEST, highest, old_highest)},
              "scope": "One grade-six primitive highest-to-cyclic payload, independently checked phase and exact wedge relation to grade eight. This does not certify the other primitive descendants, dressed normalization, GPU capacity, C/Fhat or selector."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(cyclic))


if __name__ == "__main__":
    main()
