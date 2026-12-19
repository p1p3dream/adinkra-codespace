#!/usr/bin/env python3
"""Export exact transverse 144 source vectors by the B5 e1 root action."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INPUT_REPORT = BASE / "actual-image-psi-q2-theta21-30001-gauge-sources.json"
OUT_REPORT = BASE / "actual-image-psi-q2-theta21-30001-144-sources.json"


def combine(*terms):
    result = defaultdict(int)
    for state, coefficient in terms:
        for mask, value in state.items():
            result[mask] += coefficient * value
    return {mask: value for mask, value in result.items() if value}


def raise_simple(root, state):
    return source_step(state, root, True)


def raise_e1(state):
    # E_e1 = [E1,[E2,[E3,[E4,E5]]]].
    action = lambda x: raise_simple(4, x)
    for root in (3, 2, 1, 0):
        prior = action
        action = lambda x, prior=prior, root=root: combine(
            (raise_simple(root, prior(x)), 1),
            (prior(raise_simple(root, x)), -1),
        )
    return action(state)


def fifth_d5_raise(state):
    e3 = lambda x: raise_simple(3, x)
    e4 = lambda x: raise_simple(4, x)
    return combine((e4(e4(e3(state))), 1),
                   (e4(e3(e4(state))), -2),
                   (e3(e4(e4(state))), 1))


def read_source(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    state = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i)
                 for i in range(count))
    assert len(state) == count
    return state, hashlib.sha256(blob).hexdigest()


def serialize(state):
    blob = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        assert -(1 << 63) <= value < (1 << 63)
        blob.extend(struct.pack("<Iq", mask, value))
    return bytes(blob)


def weight(mask):
    return tuple(sum(WEIGHTS[index][axis] for index in range(32)
                     if mask >> index & 1) for axis in range(5))


def main():
    report_blob = INPUT_REPORT.read_bytes()
    source_report = json.loads(report_blob)
    assert source_report["schema"] == "p06-psi-q2-theta21-30001-gauge-sources-v1"
    assert source_report["raw_PBW_source_to_projected_gauge_divisor"] == 780
    output = []
    for chirality in ("plus", "minus"):
        target_weight = (3, 1, 1, 1, 1 if chirality == "plus" else -1)
        for copy in (1, 2):
            bound = next(item for item in source_report["output"]
                         if item["chirality"] == chirality and item["copy"] == copy)
            source = BASE / f"actual-image-psi-q2-theta21-30001-gauge-{chirality}-copy{copy}.bin"
            state, digest = read_source(source)
            assert digest == bound["sha256"]
            raised = raise_e1(state)
            assert raised and all(mask.bit_count() == 21 and weight(mask) == target_weight
                                  for mask in raised)
            assert all(not raise_simple(root, raised) for root in range(4))
            assert not fifth_d5_raise(raised)
            payload = serialize(raised)
            target = BASE / f"actual-image-psi-q2-theta21-30001-144{chirality}-copy{copy}.bin"
            target.write_bytes(payload)
            first_mask, first_coefficient = min(raised.items())
            output.append({
                "chirality": chirality,
                "copy": copy,
                "source_sha256": digest,
                "path": str(target.relative_to(ROOT)),
                "sha256": hashlib.sha256(payload).hexdigest(),
                "support": len(raised),
                "max_abs": max(map(abs, raised.values())),
                "first_mask": first_mask,
                "first_coefficient": first_coefficient,
                "d5_highest_checks": 5,
            })
    receipt = {
        "schema": "p06-psi-q2-theta21-30001-144-sources-v1",
        "gauge_source_report_sha256": hashlib.sha256(report_blob).hexdigest(),
        "root_action": "E_e1=[E1,[E2,[E3,[E4,E5]]]]",
        "abstract_factor": "E_e1(z^3 e_s)=6 z^2 v1 e_s",
        "field_normalization": "Each exported integer payload equals 4680 times the same 30001 embedding evaluated on P30001(z^2 v1 e_s); archived gauge payload equals 780 times its gauge evaluation.",
        "field_to_D_reversal_sign_theta21": 1,
        "output": output,
        "scope": "Exact transverse 144 highest source exports for two theta21 30001 copies and both chiralities. No M/N, Fhat, or off-shell conclusion.",
    }
    OUT_REPORT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT_REPORT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
