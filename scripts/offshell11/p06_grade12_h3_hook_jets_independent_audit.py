#!/usr/bin/env python3
"""Independent exact N3-filtered exterior audit of grade12 q4 hook jets."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade12-h3-hook-filtered-jets.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h3-hook-jets-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def filtered_three(source, rotor):
    options = []
    for old in range(32):
        choices = [(new, int(rotor[new, old])) for new in range(32) if rotor[new, old]]
        assert len(choices) == 2
        options.append((next(x for x in choices if x[0] >= 16),
                        next(x for x in choices if x[0] < 16)))
    output = defaultdict(int)
    selections = tuple(itertools.combinations(range(12), 3))
    for mask, coeff in source.items():
        old = [i for i in range(32) if mask & (1 << i)]
        assert len(old) == 12
        chosen_options = [options[i] for i in old]
        for radical_positions in selections:
            radical_positions = set(radical_positions)
            chosen = [pair[1 if position in radical_positions else 0]
                      for position, pair in enumerate(chosen_options)]
            indices = [new for new, _ in chosen]
            if len(set(indices)) != 12:
                continue
            sign = -1 if sum(indices[i] > indices[j]
                             for i in range(12) for j in range(i + 1, 12)) & 1 else 1
            outmask = sum(1 << index for index in indices)
            value = sign * coeff
            for _, multiplier in chosen:
                value *= multiplier
            output[outmask] += value
    return {mask: value for mask, value in output.items() if value}


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and len(producer["entries"]) == 6
    blob = fock.GAMMA.read_bytes()
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    rotor = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    entries = []
    for item in producer["entries"][:4]:
        name = item["name"]
        formal_path = P06 / f"actual-image-curvature-fourform-grade12-{name}-common-formal.bin"
        formal = read(formal_path, b"P06F14I1")
        raw = filtered_three(formal, rotor)
        assert all(v % 2 == 0 for v in raw.values())
        actual = {mask: value // 2 for mask, value in raw.items()}
        saved = read(ROOT / item["split_payload"], b"P06H12J3")
        assert actual == saved and len(actual) == item["split_h3_support"]
        assert all((mask & 65535).bit_count() == 3 for mask in actual)
        entries.append({"name": name, "formal_support": len(formal),
                        "split_h3_support": len(actual),
                        "first_cell": list(min(actual.items())),
                        "formal_sha256": sha(formal_path),
                        "split_sha256": sha(ROOT / item["split_payload"])})
        print(name, len(formal), len(actual), flush=True)
    for item in producer["entries"][4:]:
        path = ROOT / item["split_payload"]
        assert sha(path) == item["split_payload_sha256"]
        assert item["height"] == 3 and item["radical_degree"] == 1 and item["s_order"] == 1
        entries.append({"name": item["name"], "s_dressed_grade16_reuse_sha256": sha(path)})
    report = {"schema": "p06-grade12-h3-hook-jets-independent-audit-v1", "passed": True,
              "entries": entries,
              "common_input": "i_p(w1 wedge B)=B/2",
              "height": "q4 N3 gives h3; q6 N1 with one explicit s gives h3",
              "input_sha256": {str(PRODUCER.relative_to(ROOT)): sha(PRODUCER)},
              "scope": "Independent complete four-source N3 exterior/phase and half-scale replay plus two s-dressed grade16 payload bindings. No h3 selector target or ambient N2/sN0 correction inference."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
