#!/usr/bin/env python3
"""Independent direct theta-pair scalar contraction of fixed theta8 source."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE_AUDIT = BASE / "theta8_leading_28term_full_source_abi_independent_audit.json"
SYMBOL_AUDIT = BASE / "theta8_leading_28term_full_symbol_independent_audit.json"
TARGET_AUDIT = BASE / "theta8_leading_scalar_target_independent_audit.json"
PRIMARY = BASE / "theta8_leading_28term_full_symbol_receipt.json"
OUT = BASE / "theta8_leading_28term_scalar_independent_audit.json"
TARGETS = (516096, 1468416)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bit_sign(mask: int, bit: int) -> int:
    return -1 if (mask & ((1 << bit)-1)).bit_count() & 1 else 1


def pair_sign(mask: int, first: int, second: int) -> int:
    return bit_sign(mask, first) * bit_sign(mask ^ (1 << first), second)


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def main():
    source = json.loads(SOURCE_AUDIT.read_text())
    symbol = json.loads(SYMBOL_AUDIT.read_text())
    target = json.loads(TARGET_AUDIT.read_text())
    primary = json.loads(PRIMARY.read_text())
    assert source["passed"] and symbol["passed"] and target["passed"] and primary["passed"]
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]] + h
    metric = [1, -1] + [1]*9
    forms = list(itertools.combinations(range(11), 4))
    four_cache = {}
    totals = [[0, 0], [0, 0]]
    hits = 0
    records = 0
    for group in ("3_84p", "4_126", "4_36", "5_84n"):
        path = BASE / f"theta8_leading_28term_physical_k{group}.bin"
        with path.open("rb") as stream:
            assert stream.read(8) == b"TH8PHY01"
            count, = struct.unpack("<Q", stream.read(8))
            for _ in range(count):
                form, mask, real, imag = struct.unpack("<IIii", stream.read(16))
                records += 1
                for index, selected in enumerate(TARGETS):
                    if mask & selected != selected:
                        continue
                    extra = mask ^ selected
                    if extra.bit_count() != 2:
                        continue
                    first = (extra & -extra).bit_length()-1
                    second = (extra ^ (1 << first)).bit_length()-1
                    assert first < second
                    if form not in four_cache:
                        four, _ = jet.matrices(gamma, c, metric, forms[form])
                        four_cache[form] = four
                    action = image.gaussian(four_cache[form][first, second])
                    if action == (0, 0):
                        continue
                    coeff = mul((real, imag), action)
                    sign = pair_sign(mask, first, second)
                    totals[index][0] += sign * coeff[0]
                    totals[index][1] += sign * coeff[1]
                    hits += 1
            assert stream.read(1) == b""
        print(group, count, hits, flush=True)
    assert records == 24411536
    assert totals == [[3717120, 0], [-50181120, 0]]
    assert [totals[0][0], totals[1][0]] == [x[0] for x in primary["scalar_coordinates"]]
    report = {
        "schema": "direct-splitting-fourform330-theta8-scalar-independent-audit-v1",
        "passed": True,
        "all_physical_records_scanned": records,
        "scalar_action_hits": hits,
        "scalar_target_masks": list(TARGETS),
        "direct_scalar_coordinates": totals,
        "primary_sha256": sha(PRIMARY),
        "source_abi_independent_sha256": sha(SOURCE_AUDIT),
        "projected_d_independent_sha256": sha(SYMBOL_AUDIT),
        "scalar_target_independent_sha256": sha(TARGET_AUDIT),
        "scope": "Direct exact theta-pair contraction of the fixed 28-term paired physical source gives two nonzero scalar target coordinates. Combined with complete two-singlet target detection. Momentum lift, C_sigma and Fhat remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
