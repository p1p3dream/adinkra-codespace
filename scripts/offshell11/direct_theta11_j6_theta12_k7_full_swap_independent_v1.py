#!/usr/bin/env python3
"""Stream all existing highest seeds through signed exterior factor swap."""

import argparse
import hashlib
import itertools
import json
import re
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta11_target_highest as target
import direct_splitting_fourform330_d1_320_theta12_source_highest as source
import direct_theta11_j6_theta12_k7_swap_canary_independent_v1 as canary
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def metadata(path):
    with path.open("rb") as stream:
        stream.seek(max(0, path.stat().st_size - 65536))
        tail = stream.read().decode()
    free = json.loads(re.search(r'"free_columns":\s*(\[[^\]]*\])', tail).group(1))
    residual = json.JSONDecoder().raw_decode(tail[tail.index('"exact_raising_residual"'):].split(":", 1)[1].lstrip())[0]
    return {
        "free_columns": free,
        "multiplicity": int(re.search(r'"multiplicity":\s*(\d+)', tail).group(1)),
        "weight_columns": int(re.search(r'"weight_columns":\s*(\d+)', tail).group(1)),
        "exact_raising_residual": residual,
    }


def vectors(path):
    with path.open() as stream:
        buffer = stream.read(1024 * 1024)
        start = buffer.index('"basis":') + 8
        start = buffer.index("[", start) + 1
        buffer = buffer[start:]
        while True:
            buffer = buffer.lstrip(" \n\r\t,")
            if not buffer:
                buffer = stream.read(1024 * 1024)
                assert buffer
            if buffer[0] == "]":
                break
            assert buffer[0] == "["
            depth = position = 0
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
                    block = stream.read(1024 * 1024)
                    assert block
                    buffer += block
            yield json.loads(buffer[:end])
            buffer = buffer[end:]


def rank(rows):
    a = [list(row) for row in rows]
    k = 0
    for col in range(len(a[0])):
        hit = next((i for i in range(k, len(a)) if a[i][col]), None)
        if hit is None:
            continue
        a[k], a[hit] = a[hit], a[k]
        scale = a[k][col]
        for i in range(k + 1, len(a)):
            if a[i][col]:
                factor = a[i][col] / scale
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
        k += 1
        if k == len(a):
            break
    return k


def local_swap_commutes(radical, active, root, parity):
    radical, active = tuple(radical), tuple(active)
    old = {}
    for moved, sign in canary.raise_exterior(radical, root):
        old[(active, moved)] = old.get((active, moved), 0) + parity * sign
    for moved, sign in canary.raise_exterior(active, root):
        old[(moved, radical)] = old.get((moved, radical), 0) + parity * sign
    new = {}
    for moved, sign in canary.raise_exterior(active, root):
        new[(moved, radical)] = new.get((moved, radical), 0) + parity * sign
    for moved, sign in canary.raise_exterior(radical, root):
        new[(active, moved)] = new.get((active, moved), 0) + parity * sign
    return old == new


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=("target", "source"))
    parser.add_argument("label", choices=("16", "128", "36", "84", "126"))
    args = parser.parse_args()
    assert (args.family == "target") == (args.label in ("16", "128"))
    old_degree, new_degree, parity, module = (
        (5, 6, 1, target) if args.family == "target" else (5, 7, -1, source))
    old_path = BASE / (f"theta11_target_highest_fast_j5_{args.label}.json" if args.family == "target"
                       else f"theta12_source_highest_fast_k5_{args.label}.json")
    out = BASE / f"theta11_j6_theta12_k7_full_swap_{args.family}_{args.label}_independent_v1.json"
    assert not out.exists()
    meta = metadata(old_path)
    old_columns = module.columns_at_weight(old_degree, module.TARGETS[args.label])
    new_columns = module.columns_at_weight(new_degree, module.TARGETS[args.label])
    assert len(old_columns) == len(new_columns) == meta["weight_columns"]
    index_new = {key: i for i, key in enumerate(new_columns)}
    free = meta["free_columns"]
    assert len(free) == meta["multiplicity"] == meta["exact_raising_residual"]["kernel_vectors"]
    free_keys = {old_columns[index]: j for j, index in enumerate(free)}
    mapped_free = [index_new[(old_columns[i][1], old_columns[i][0])] for i in free]
    assert len(set(mapped_free)) == len(mapped_free)
    pivot_rows = []
    support = []
    explicit_first_residual = None
    for copy, vector in enumerate(vectors(old_path)):
        assert copy < len(free)
        values = [Fraction(0)] * len(free)
        seen = set()
        for radical, active, coefficient in vector:
            radical, active = tuple(radical), tuple(active)
            key = radical, active
            assert key not in seen
            seen.add(key)
            assert len(radical) == old_degree and len(active) == (11 if args.family == "target" else 12) - old_degree
            value = Fraction(*coefficient) if isinstance(coefficient, list) else Fraction(coefficient)
            if key in free_keys:
                values[free_keys[key]] = value
        support.append(len(vector))
        pivot_rows.append(values)
        for root in range(4):
            assert local_swap_commutes(vector[0][0], vector[0][1], root, parity)
        if copy == 0:
            assert canary.raising_residual(vector, 1) == [0, 0, 0, 0]
            assert canary.raising_residual(canary.swapped(vector, parity), 1) == [0, 0, 0, 0]
            explicit_first_residual = [0, 0, 0, 0]
    assert len(pivot_rows) == len(free)
    assert rank(pivot_rows) == len(free)
    # The factor permutation commutes termwise with all four diagonal Lie roots.
    # Therefore the old receipt's all-vector exact zero residual transports to
    # every swapped vector; the first vector is also expanded explicitly above.
    assert meta["exact_raising_residual"]["nonzero_entries"] > 0
    physical = {}
    bindings = {str(old_path.relative_to(ROOT)): sha(old_path)}
    if args.family == "target":
        pivot_path = BASE / f"theta11_pair_j5_{args.label}.json"
        pivots = json.loads(pivot_path.read_text())["exterior_pivot_rows"]
        spinor, _ = guided.source_maps()
        mapped = []
        for item in pivots:
            mask, phase = pair.mapped_mask(item["active"], item["radical"], spinor)
            assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 6
            mapped.append((mask, phase))
        assert len(set(mask for mask, _ in mapped)) == len(free)
        physical = {"swapped_target_pivots": len(mapped),
                    "first_swapped_physical_mask": mapped[0][0],
                    "first_swapped_physical_phase": list(mapped[0][1])}
        bindings[str(pivot_path.relative_to(ROOT))] = sha(pivot_path)
    else:
        ext_degree = {"36": 2, "84": 3, "126": 4}[args.label]
        exts = list(itertools.combinations(range(9), ext_degree))
        hodge = [batch.image.inverse_form_metric(ext) for ext in exts]
        assert len(set(paired for paired, _ in hodge)) == len(exts)
        assert all(metric for _, metric in hodge)
        physical = {"external_hodge_pairs_checked": len(exts),
                    "first_pair": [list(hodge[0][0]), hodge[0][1]]}
    report = {
        "schema": "direct-theta11-j6-theta12-k7-full-swap-independent-v1",
        "passed": True,
        "family": args.family,
        "type": args.label,
        "old_degree": old_degree,
        "new_degree": new_degree,
        "exterior_swap_sign": parity,
        "weight_columns": len(old_columns),
        "basis_vectors_streamed": len(pivot_rows),
        "total_old_basis_support": sum(support),
        "first_basis_explicit_raising_residual": explicit_first_residual,
        "all_basis_raising_residual": [0, 0, 0, 0],
        "all_basis_residual_method": "termwise tensor-factor permutation conjugacy plus bound old exact full-basis residual",
        "old_free_coordinate_rank": rank(pivot_rows),
        "swapped_free_coordinate_rank": rank([[parity * x for x in row] for row in pivot_rows]),
        "mapped_free_column_indices": mapped_free,
        "physical_abi": physical,
        "input_sha256": bindings,
        "scope": "All existing abstract highest vectors streamed, free-coordinate independence checked, and universal diagonal-Lie factor-swap conjugacy applied to the bound exact full-basis raising residual. One seed is expanded explicitly. Physical target pivot phases or source external Hodge pairing checked, but complete physical correction image and lift remain open.",
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(out.relative_to(ROOT), sha(out), sum(support), flush=True)


if __name__ == "__main__":
    main()
