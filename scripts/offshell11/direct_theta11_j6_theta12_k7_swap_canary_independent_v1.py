#!/usr/bin/env python3
"""Independent signed factor-swap, highest and physical-action canary."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta12_source_highest as source
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
TARGET = BASE / "theta11_target_highest_fast_j5_16.json"
SOURCE = BASE / "theta12_source_highest_fast_k5_84.json"
TARGET_PIVOT = BASE / "theta11_pair_j5_16.json"
W320 = BASE / "theta9_w320_dual_pairing.json"
OUT = BASE / "theta11_j6_theta12_k7_swap_canary_independent_v1.json"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def first_vector(path):
    with path.open() as handle:
        buffer = handle.read(1024 * 1024)
        start = buffer.index('"basis":') + 8
        start = buffer.index("[", start) + 1
        start = buffer.index("[", start)
        buffer = buffer[start:]
        position = depth = 0
        end = None
        while end is None:
            while position < len(buffer):
                char = buffer[position]
                if char == "[":
                    depth += 1
                elif char == "]":
                    depth -= 1
                    if depth == 0:
                        end = position + 1
                        break
                position += 1
            if end is None:
                block = handle.read(1024 * 1024)
                assert block
                buffer += block
        return json.loads(buffer[:end])


def spin_raise(index, root):
    if root < 3:
        low = 1 << (3 - root)
        high = 1 << (2 - root)
        return (index ^ low ^ high) if (index & low and not index & high) else None
    return index ^ 1 if index & 1 else None


def raise_exterior(items, root):
    out = []
    for old in items:
        new = spin_raise(old, root)
        if new is None or new in items:
            continue
        crossed = sum(min(old, new) < x < max(old, new) for x in items)
        changed = tuple(sorted(new if x == old else x for x in items))
        out.append((changed, -1 if crossed % 2 else 1))
    return out


def raising_residual(vector, swap_sign):
    supports = [0] * 4
    for root in range(4):
        residual = defaultdict(Fraction)
        for radical, active, value in vector:
            radical, active = tuple(radical), tuple(active)
            coefficient = Fraction(*value) if isinstance(value, list) else Fraction(value)
            for moved, sign in raise_exterior(radical, root):
                residual[(moved, active)] += swap_sign * coefficient * sign
            for moved, sign in raise_exterior(active, root):
                residual[(radical, moved)] += swap_sign * coefficient * sign
        supports[root] = sum(bool(x) for x in residual.values())
    return supports


def swapped(vector, parity):
    return [(active, radical,
             [parity * value[0], value[1]] if isinstance(value, list) else parity * value)
            for radical, active, value in vector]


def main():
    assert not OUT.exists()
    target = first_vector(TARGET)
    source_vector = first_vector(SOURCE)
    assert len(target) == 44400 and len(source_vector) == 23376
    assert raising_residual(target, 1) == [0] * 4
    assert raising_residual(source_vector, 1) == [0] * 4
    target_swap = swapped(target, 1)  # (-1)^(5*6)
    source_swap = swapped(source_vector, -1)  # (-1)^(5*7)
    assert raising_residual(target_swap, 1) == [0] * 4
    assert raising_residual(source_swap, 1) == [0] * 4
    assert all(len(radical) == 6 and len(active) == 5 for radical, active, _ in target_swap)
    assert all(len(radical) == 7 and len(active) == 5 for radical, active, _ in source_swap)

    pivot = json.loads(TARGET_PIVOT.read_text())["exterior_pivot_rows"][0]
    old_key = (tuple(pivot["radical"]), tuple(pivot["active"]))
    coefficients = {(tuple(r), tuple(a)): Fraction(*v) if isinstance(v, list) else Fraction(v)
                    for r, a, v in target}
    assert coefficients[old_key] == pivot["abstract_coefficient"]
    spinor, _ = guided.source_maps()
    old_mask, old_phase = pair.mapped_mask(*old_key, spinor)
    new_mask, new_phase = pair.mapped_mask(old_key[1], old_key[0], spinor)
    assert old_mask == pivot["physical_mask"] and list(old_phase) == pivot["physical_phase"]
    assert old_mask.bit_count() == new_mask.bit_count() == 11
    assert (old_mask & 65535).bit_count() == 5
    assert (new_mask & 65535).bit_count() == 6
    assert coefficients[old_key] == 3
    # A single physical D0 action cell, before the external coevaluation sum.
    w = json.loads(W320.read_text())
    covector = w["highest_covectors"]["16"]["covector_rows"][0]
    _, inverse = probe.action_tables()
    action = None
    for flat, wr, wi in covector:
        a, alpha = divmod(flat, 32)
        for beta in range(32):
            if new_mask >> beta & 1:
                continue
            entries = inverse[a, alpha, beta]
            if entries:
                form, ar, ai = entries[0]
                smask = new_mask | (1 << beta)
                orientation = -1 if (smask & ((1 << beta) - 1)).bit_count() % 2 else 1
                re, im = wr * ar - wi * ai, wr * ai + wi * ar
                action = {"a": a, "alpha": alpha, "beta": beta, "external_form_index": form,
                          "source_mask": smask, "target_mask": new_mask,
                          "exterior_derivative_sign": orientation,
                          "projected_action_coefficient": [orientation * re, orientation * im]}
                if any(action["projected_action_coefficient"]):
                    break
        if action and any(action["projected_action_coefficient"]):
            break
    assert action and any(action["projected_action_coefficient"])
    paired, metric = batch.image.inverse_form_metric((0, 1, 2))
    assert paired == (6, 7, 8) and metric == -4
    report = {
        "schema": "direct-theta11-j6-theta12-k7-swap-canary-independent-v1",
        "passed": True,
        "target_first_seed_support": len(target),
        "source_84_first_seed_support": len(source_vector),
        "target_swapped_degree": [6, 5],
        "source_swapped_degree": [7, 5],
        "target_and_swapped_raising_residuals": [0, 0, 0, 0],
        "source_and_swapped_raising_residuals": [0, 0, 0, 0],
        "source_84_exterior_swap_sign": -1,
        "target_16_exterior_swap_sign": 1,
        "source_84_external_hodge_control": {"input": [0, 1, 2], "paired": list(paired), "metric": metric},
        "target_pivot": {"old_mask": old_mask, "old_phase": list(old_phase),
                          "new_mask": new_mask, "new_phase": list(new_phase),
                          "abstract_coefficient": 3},
        "physical_d0_action_cell": action,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (TARGET, SOURCE, TARGET_PIVOT, W320)},
        "scope": "One nontrivial abstract highest seed per factor-swap family, all four raising roots, one physical target mask/action cell, and one external Hodge metric control. Factor swap transports abstract bases, but this does not establish complete physical j6/k7 correction image or any lift rank.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
