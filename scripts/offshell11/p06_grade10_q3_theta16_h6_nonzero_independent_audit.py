#!/usr/bin/env python3
"""One exact nonzero common-parameter N6 jet of the primitive q3 theta16 source."""

import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-h6-nonzero-independent-audit-v1.json"
sys.path.insert(0, str(ROOT / "scripts/offshell11"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n, = struct.unpack_from("<I", blob, 8)
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def reverse(mask):
    return int(f"{mask:032b}"[::-1], 2)


def rotor_cell(formal, target, reverse_options):
    outputs = [i for i in range(32) if target >> i & 1]
    assert len(outputs) == 16 and (target & 65535).bit_count() == 6
    total = 0
    contributions = 0
    for assignment in itertools.product(*(reverse_options[i] for i in outputs)):
        old = [i for i, _ in assignment]
        if len(set(old)) != 16:
            continue
        value = formal.get(sum(1 << i for i in old), 0)
        if not value:
            continue
        inversions = sum(old[i] > old[j] for i in range(16) for j in range(i + 1, 16))
        if inversions & 1:
            value = -value
        for _, coefficient in assignment:
            value *= coefficient
        total += value
        contributions += 1
    return total, contributions


def main():
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign

    producer_path = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
    source_audit_path = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json"
    options_path = P06 / "actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin"
    producer = json.loads(producer_path.read_text())
    source_audit = json.loads(source_audit_path.read_text())
    assert producer["passed"] and source_audit["passed"]
    source_path = ROOT / producer["entries"][0]["payload"]
    assert sha(source_path) == producer["entries"][0]["payload_sha256"]
    cyclic = read(source_path)
    theta = {}
    for mask, value in cyclic.items():
        old = reverse(mask ^ 0xffffffff)
        factor = -1
        for i in range(32):
            if old >> i & 1:
                factor *= sign(i)
        theta[old] = factor * value
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    assert theta
    formal = {}
    for mask, value in theta.items():
        factor = 1  # theta degree sixteen has even reversal parity
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        old = mask ^ 0xffffffff
        bridge_parity = sum(i for i in range(32) if old >> i & 1) + 16 * 17 // 2
        if bridge_parity & 1:
            factor = -factor
        for i in range(32):
            if old >> i & 1:
                factor *= sign(i)
        formal[old] = factor * value
    assert all(mask.bit_count() == 16 for mask in formal)
    packed = struct.unpack("<128i", options_path.read_bytes())
    options = [((packed[4 * i], packed[4 * i + 1]),
                (packed[4 * i + 2], packed[4 * i + 3])) for i in range(32)]
    reverse_options = {i: [] for i in range(32)}
    for old, pair in enumerate(options):
        for out, coefficient in pair:
            reverse_options[out].append((old, coefficient))
    assert all(len(pair) == 2 for pair in reverse_options.values())
    witness = None
    tested = 0
    for old_mask, _ in sorted(formal.items())[:100]:
        old_indices = [i for i in range(32) if old_mask >> i & 1]
        radical, active = [], []
        for i in old_indices:
            pair = options[i]
            radical.append(pair[0] if pair[0][0] < 16 else pair[1])
            active.append(pair[1] if pair[0][0] < 16 else pair[0])
        for subset in itertools.combinations(range(16), 6):
            chosen = set(subset)
            outputs = [radical[i][0] if i in chosen else active[i][0]
                       for i in range(16)]
            if len(set(outputs)) != 16:
                continue
            target = sum(1 << i for i in outputs)
            numerator, contributions = rotor_cell(formal, target, reverse_options)
            tested += 1
            if numerator:
                assert numerator % 2 == 0
                witness = (old_mask, target, numerator // 2, contributions)
                break
        if witness:
            break
    assert witness is not None
    result = {
        "schema": "p06-grade10-q3-theta16-h6-nonzero-independent-audit-v1",
        "passed": True,
        "source": producer["entries"][0]["name"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (producer_path, source_audit_path, source_path, options_path)},
        "lowered_theta_support": len(theta),
        "common_formal_support": len(formal),
        "target_cells_tested": tested,
        "witness_old_formal_mask": witness[0],
        "witness_split_mask": witness[1],
        "witness_N6_common_A_prime_coefficient": witness[2],
        "witness_nonzero_reverse_assignments": witness[3],
        "scope": "Exact one-cell N6/h6 common-A-prime split jet of primitive q3 theta16 10010. Nonzero source jet only, not Fhat target or ambient correction selector.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), witness, flush=True)


if __name__ == "__main__":
    main()
