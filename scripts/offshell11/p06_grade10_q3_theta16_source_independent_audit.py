#!/usr/bin/env python3
"""Independent archive, Lefschetz, D5, and cyclic replay for q3 theta16."""

import hashlib
import json
import math
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count, = struct.unpack_from("<I", blob, 8)
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def reverse32(mask):
    return int(f"{mask:032b}"[::-1], 2)


def pair_raise(source):
    """Forward L wedge, not the producer's inverse coefficient lookup."""
    from collections import defaultdict
    out = defaultdict(int)
    for mask, value in source.items():
        for i in range(16):
            pair = (1 << i) | (1 << (31 - i))
            if mask & pair:
                continue
            crossings = (mask & ((1 << i) - 1)).bit_count()
            crossings += (mask & ((1 << (31 - i)) - 1)).bit_count()
            wedge = -1 if crossings & 1 else 1
            pair_phase = -1 if (i & 21).bit_count() & 1 else 1
            out[mask | pair] += pair_phase * wedge * value
    return {mask: value for mask, value in out.items() if value}


def main():
    import p06_grade10_q4_30100_source_independent_audit as prior
    from generate_level18_direct_kernels import half_groups, highest, weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign

    producer_path = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
    old10010_path = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json"
    old20100_path = P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
    path_basis_path = P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
    field_path = P06 / "actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json"
    producer, old10010, old20100, path_basis, field = [
        json.loads(p.read_text()) for p in
        (producer_path, old10010_path, old20100_path, path_basis_path, field_path)]
    assert all(item["passed"] for item in (producer, old10010, old20100, field))
    assert len(producer["entries"]) == 4
    assert str(old10010["physical_opposite_pairing"]) == "7/8"
    assert field["q3_20100"]["opposite_invariant_pairing"] == "9"
    routes10010 = [tuple(path) for path in old10010["D5_paths"]]
    routes20100 = [tuple(path) for path in path_basis["final_paths"]]
    coefficients10010 = old10010["integer_path_coefficients"]
    coefficients20100 = old20100["integer_path_coefficients"]
    assert len(routes10010) == len(coefficients10010) == 11
    assert len(routes20100) == len(coefficients20100) == 21
    basis16_10010 = weight_basis(16, highest("10010"), half_groups(0), half_groups(16))
    basis14_20100 = weight_basis(14, highest("20100"), half_groups(0), half_groups(16))
    inputs = [producer_path, old10010_path, old20100_path, path_basis_path, field_path]
    entries = []
    for item in producer["entries"]:
        label = "10010" if "10010" in item["name"] else "20100"
        base = ROOT / item["highest_archive"]
        basis = basis16_10010 if label == "10010" else basis14_20100
        blob = base.read_bytes()
        assert len(blob) == 2 * len(basis)
        values = struct.unpack("<" + "h" * len(basis), blob)
        seed = {mask: value for mask, value in zip(basis, values) if value}
        assert sha(base) == item["highest_archive_sha256"]
        highest16 = seed if label == "10010" else pair_raise(seed)
        assert len(highest16) == item["highest16_support"]
        assert all(not source_step(highest16, root, True) for root in range(5))
        routes = routes10010 if label == "10010" else routes20100
        coeffs = coefficients10010 if label == "10010" else coefficients20100
        positive = prior.descend(highest16, routes, coeffs, source_step)
        divisor = math.gcd(*positive.values())
        positive = {mask: value // divisor for mask, value in positive.items()}
        assert len(positive) == item["D5_support"]
        assert divisor == item["D5_divisor"]
        cyclic_path = ROOT / item["payload"]
        cyclic = read_payload(cyclic_path)
        assert len(cyclic) == len(positive)
        rebuilt = {}
        for mask, value in cyclic.items():
            old_mask = reverse32(mask ^ 0xffffffff)
            factor = -1
            for i in range(32):
                if old_mask >> i & 1:
                    factor *= sign(i)
            rebuilt[old_mask] = factor * value
        assert rebuilt == positive
        assert sha(cyclic_path) == item["payload_sha256"]
        inputs.extend((base, cyclic_path))
        entries.append({"name": item["name"], "highest16_support": len(highest16),
                        "D5_support": len(positive), "D5_divisor": divisor,
                        "all_cyclic_masks_equal": True})
        print(item["name"], len(highest16), len(positive), flush=True)
    result = {
        "schema": "p06-grade10-q3-theta16-source-independent-audit-v1",
        "passed": True,
        "entries": entries,
        "field_pairing_10010": "7/8",
        "field_pairing_20100": "9",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
        "scope": "Independent archived highest, forward Lefschetz L, D5 descendant, and all-mask inverse cyclic replay for four primitive q3 theta16 sources. Null split jets, C_sigma, Fhat, and selector open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
