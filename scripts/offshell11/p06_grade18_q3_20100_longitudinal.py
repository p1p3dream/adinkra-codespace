#!/usr/bin/env python3
"""D5 longitudinal120 descendant of the grade18 theta24 20100 seed."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SEEDS = BASE / "actual-image-curvature-fourform-grade18-hook-highest-seeds.json"
SEED = BASE / "actual-image-curvature-fourform-grade18-20100-theta24-highest.bin"
PATHS = BASE / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
OLD = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-theta24-longitudinal.bin"
RECEIPT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def main() -> None:
    seeds = json.loads(SEEDS.read_text())
    assert seeds["passed"] and seeds["seeds"][0]["payload_sha256"] == sha(SEED)
    old = json.loads(OLD.read_text())
    paths = [tuple(x) for x in json.loads(PATHS.read_text())["final_paths"]]
    coeffs = old["integer_path_coefficients"]
    assert len(paths) == len(coeffs) == 21
    seed = parse(SEED, b"P06G18H1")
    state = defaultdict(int)
    for path, coefficient in zip(paths, coeffs):
        if not coefficient:
            continue
        descendant = seed
        for root in path:
            descendant = source_step(descendant, root, False)
        for mask, value in descendant.items():
            state[mask] += coefficient * value
    state = {mask: value for mask, value in state.items() if value}
    assert state and all(not source_step(state, root, True) for root in range(4))
    assert not fifth(state)
    assert all(mask.bit_count() == 24 and
               tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                     for axis in range(5)) == (2, 2, 2, 0, 0) for mask in state)
    divisor = math.gcd(*state.values())
    state = {mask: value // divisor for mask, value in state.items()}
    OUT.write_bytes(b"P06G3LD1" + struct.pack("<I", len(state)) +
                    b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(state.items())))
    receipt = {
        "schema": "p06-grade18-q3-20100-longitudinal-v1", "passed": True,
        "seed_sha256": sha(SEED), "old_path_sha256": sha(PATHS),
        "old_path_coefficients": coeffs, "five_D5_raising_checks": True,
        "theta_degree": 24, "source_support": len(state),
        "max_abs": max(map(abs, state.values())), "source_gcd": divisor,
        "first_cell": list(min(state.items())),
        "payload": str(OUT.relative_to(ROOT)), "payload_sha256": sha(OUT),
        "scope": "Unique D5 longitudinal120 descendant in theta24 20100, with free Hom scale. Physical field pairing, cyclic GPU payload, C_sigma, and selector untested.",
    }
    RECEIPT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
