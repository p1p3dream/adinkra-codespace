#!/usr/bin/env python3
"""All-mask independent D5/cyclic replay of grade12 q3 theta18 20100 copies."""
from __future__ import annotations

import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))

from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_grade12_q1_q2_cyclic_independent_audit import read_payload, sha, transport
from p06_grade12_q5_30010_copies_independent_audit import read_positive

P06 = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json"
REFERENCE = P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
WEIGHTS = P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-20100-independent-audit.json"


def det3(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def main():
    primary = json.loads(PRIMARY.read_text())
    paths = [tuple(path) for path in json.loads(REFERENCE.read_text())["final_paths"]]
    coefficients = json.loads(WEIGHTS.read_text())["integer_path_coefficients"]
    assert primary["passed"] and len(paths) == len(coefficients) == 21
    basis = weight_basis(18, highest("20100"), half_groups(0), half_groups(16))
    assert len(basis) == primary["source_weight_basis_columns"]
    states = []
    summaries = []
    for copy in (1,2,3):
        saved = primary["entries"][copy-1]
        archive = ARCH / f"level18_20100_highest_weight_kernel_{copy}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(basis)
        values = struct.unpack("<" + "h" * len(basis), blob)
        seed = {mask: value for mask, value in zip(basis, values) if value}
        assert len(seed) == saved["seed_support"]
        assert all(not source_step(seed, root, True) for root in range(5))
        remaining = Counter(path[:depth] for path in paths
                            for depth in range(1, len(path)+1))
        cache = {(): seed}
        total = defaultdict(int)
        for path, scale in zip(paths, coefficients):
            for depth in range(1, len(path)+1):
                prefix = path[:depth]
                if prefix not in cache:
                    cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
            if scale:
                for mask, value in cache[path].items():
                    total[mask] += scale * value
            for depth in range(len(path), 0, -1):
                prefix = path[:depth]
                remaining[prefix] -= 1
                if not remaining[prefix]:
                    del cache[prefix]
        descendant = {mask: value for mask, value in total.items() if value}
        assert descendant and all(not source_step(descendant, root, True)
                                  for root in range(4))
        assert not fifth(descendant)
        divisor = math.gcd(*descendant.values())
        state = {mask: value // divisor for mask, value in descendant.items()}
        positive = ROOT / saved["positive_D5"]
        payload = ROOT / saved["payload"]
        transported, phases = transport(state, 18)
        assert state == read_positive(positive)
        assert transported == read_payload(payload)
        assert phases == saved["cyclic_phase"] == [-1]
        assert divisor == saved["source_divisor"]
        assert len(state) == saved["D5_support"]
        states.append(state)
        summaries.append({"copy": copy, "D5_support": len(state),
                          "divisor": divisor, "positive_sha256": sha(positive),
                          "payload_sha256": sha(payload)})
        print(copy, len(state), flush=True)
    m1,m2,m3,expected = primary["independence_minor"]
    minor = det3([[state.get(mask,0) for state in states] for mask in (m1,m2,m3)])
    assert minor == expected != 0
    report = {"schema": "p06-grade12-q3-theta18-20100-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "path_reference_sha256": sha(REFERENCE), "copies": summaries,
              "independence_minor": primary["independence_minor"],
              "scope": "Separate cached 21-path lowering of all three archived theta18 highest seeds, exact all-mask D5 positive and cyclic formal-degree14 payload comparison, five-raise checks and copy rank3. Field normalization bound to prior E3 pairing proof. No C_sigma, Fhat or null selector inference."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
