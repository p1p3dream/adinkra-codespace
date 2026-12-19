#!/usr/bin/env python3
"""Independent reverse-minor samples of huge grade12 first h5 split jets."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade12-q3-h5-filtered-jets.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-jets-sample-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def coefficient_at(output, formal, rotor):
    output_indices = [j for j in range(32) if output & (1 << j)]
    assert len(output_indices) == 14
    options = [[(old, int(rotor[j, old])) for old in range(32) if rotor[j, old]]
               for j in output_indices]
    assert all(len(row) == 2 for row in options)
    total = 0
    for choices in itertools.product(*options):
        olds = [old for old, _ in choices]
        if len(set(olds)) != 14:
            continue
        source_mask = sum(1 << old for old in olds)
        source_value = formal.get(source_mask, 0)
        if not source_value:
            continue
        inversions = sum(olds[i] > olds[j] for i in range(14) for j in range(i+1, 14))
        term = -source_value if inversions & 1 else source_value
        for _, c in choices:
            term *= c
        total += term
    assert total % 2 == 0
    return total // 2


def main():
    source = json.loads(SOURCE.read_text())
    manifest = json.loads(MANIFEST.read_text())
    assert source["passed"] and manifest["passed"]
    blob = fock.GAMMA.read_bytes()
    gamma = np.frombuffer(blob, dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    entries = []
    for item in source["entries"]:
        name = item["name"]
        formal_path = P06 / f"actual-image-curvature-fourform-grade12-{name}-common-formal.bin"
        formal = read(formal_path, b"P06F14I1")
        split = read(ROOT / item["split_payload"], b"P06H12J5")
        assert len(formal) == item["formal_support"]
        assert len(split) == item["split_h5_support"]
        masks = sorted(split)
        positions = (0, len(masks)//4, len(masks)//2, 3*len(masks)//4, len(masks)-1)
        samples = []
        for position in positions:
            mask = masks[position]
            value = coefficient_at(mask, formal, inverse)
            assert value == split[mask]
            samples.append([mask, value])
        entries.append({"name": name, "formal_support": len(formal),
                        "split_support": len(split), "five_exact_reverse_minor_samples": samples,
                        "formal_sha256": sha(formal_path),
                        "split_sha256": sha(ROOT / item["split_payload"])})
        print(name, samples, flush=True)
    reused = []
    for item in manifest["entries"][4:]:
        path = ROOT / item["split_payload"]
        assert sha(path) == item["split_payload_sha256"]
        assert item["height"] == 5
        assert item["s_order"] in (1,2)
        assert item["radical_degree"] + 2 * item["s_order"] == 5
        reused.append({"name": item["name"], "s_order": item["s_order"],
                       "radical_degree": item["radical_degree"],
                       "source_sha256": sha(path)})
    report = {"schema": "p06-grade12-h5-jets-sample-independent-audit-v1", "passed": True,
              "primitive_q3": entries, "s_dressed_q5_q7": reused,
              "common_parameter_factor": "one-half from i_p(w1 wedge B)=B/2",
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, MANIFEST, fock.GAMMA)},
              "scope": "Twenty independent reverse-exterior exact coefficient samples across four huge q3 N5 jets, plus all three s-dressed payload/height bindings. This does not independently replay every split coefficient; selected h5 Fhat target rows have a separate full linear-functional audit."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
