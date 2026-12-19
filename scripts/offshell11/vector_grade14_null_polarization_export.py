#!/usr/bin/env python3
"""Export all eleven exact s^0 quartic 935 polarizations at a highest null ray."""

from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import export_momentum_quartic_935_source_action_v1 as source  # noqa: E402

TRANSPORT = ROOT / "results/momentum_quartic_935_target_transport_v2/normal.json.bin"
SOURCE_ACTION = ROOT / "results/momentum_quartic_935_source_action_v1/source_action.bin"
JOIN = ROOT / "results/momentum_quartic_935_source_target_join_v1/sealed_report.json"
OUT = ROOT / "results/direct_splitting_grade14_null_polarizations_20261031"
EXPECTED = {
    TRANSPORT: "b92510d471176cce0f20c4d2e81a84fce77d05a0332ebe2cf60931ec847e9840",
    SOURCE_ACTION: "7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930",
    JOIN: "ffb24d48cd7df8d0799a676bc65d116395b1095c71f8407337b867382b054e27",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spin_weight(index: int) -> tuple[int, ...]:
    return tuple(1 if not index & (1 << (4 - a)) else -1 for a in range(5))


SPIN = [spin_weight(i) for i in range(32)]
SPIN_INDEX = {w: i for i, w in enumerate(SPIN)}


def corrected_lower(index: int, root: int) -> tuple[int, int] | None:
    formal = 31 - index
    weight = list(SPIN[formal])
    if root < 4:
        weight[root] -= 2
        weight[root + 1] += 2
    else:
        weight[4] -= 2
    target = SPIN_INDEX.get(tuple(weight))
    if target is None:
        return None
    to = 31 - target
    cp = lambda i: -1 if (i & 21).bit_count() & 1 else 1
    return to, cp(to) * cp(index)


def target_lower(vector: dict[int, int], root: int) -> dict[int, int]:
    result: dict[int, int] = {}
    for mask, coefficient in vector.items():
        for index in range(32):
            if not mask & (1 << index):
                continue
            step = corrected_lower(index, root)
            if step is None:
                continue
            to, value = step
            if mask & (1 << to):
                continue
            low, high = sorted((index, to))
            between = ((1 << high) - 1) ^ ((1 << (low + 1)) - 1)
            sign = -1 if (mask & between).bit_count() & 1 else 1
            new_mask = mask ^ (1 << index) ^ (1 << to)
            result[new_mask] = result.get(new_mask, 0) + coefficient * value * sign
    return {m: x for m, x in result.items() if x}


def formal_lower(vector: dict[int, int], root: int) -> dict[int, int]:
    result: dict[int, int] = {}
    for mask, coefficient in vector.items():
        for index in range(32):
            if not mask & (1 << index):
                continue
            weight = list(SPIN[index])
            if root < 4:
                weight[root] -= 2
                weight[root + 1] += 2
            else:
                weight[4] -= 2
            to = SPIN_INDEX.get(tuple(weight))
            if to is None or mask & (1 << to):
                continue
            low, high = sorted((index, to))
            between = ((1 << high) - 1) ^ ((1 << (low + 1)) - 1)
            sign = -1 if (mask & between).bit_count() & 1 else 1
            new_mask = mask ^ (1 << index) ^ (1 << to)
            result[new_mask] = result.get(new_mask, 0) + coefficient * sign
    return {m: x for m, x in result.items() if x}


def transport(vector: dict[int, int]) -> dict[int, int]:
    cp = lambda i: -1 if (i & 21).bit_count() & 1 else 1
    result: dict[int, int] = {}
    for mask, value in vector.items():
        sign = 1
        for index in range(32):
            if mask & (1 << index):
                sign *= cp(31 - index)
        reflected = int(f"{mask:032b}"[::-1], 2)
        result[reflected] = sign * value
    return result


def solve(columns: list[dict[int, int]], target: dict[int, Fraction]) -> list[Fraction]:
    rows = sorted(set(target).union(*(set(c) for c in columns)))
    width = len(columns)
    matrix = [[Fraction(c.get(r, 0)) for c in columns] + [target.get(r, Fraction(0))] for r in rows]
    rank = 0
    for col in range(width):
        pivot = next((r for r in range(rank, len(rows)) if matrix[r][col]), None)
        if pivot is None:
            raise AssertionError("selected source paths are dependent")
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [v / scale for v in matrix[rank]]
        for r in range(len(rows)):
            if r == rank or not matrix[r][col]:
                continue
            factor = matrix[r][col]
            matrix[r] = [x - factor * y for x, y in zip(matrix[r], matrix[rank])]
        rank += 1
    if any(any(row[:width]) is False and row[width] for row in matrix):
        raise AssertionError("polarization is not in the path span")
    return [matrix[i][width] for i in range(width)]


def main() -> None:
    for path, expected in EXPECTED.items():
        if sha(path) != expected:
            raise AssertionError(f"sealed input drift: {path}")
    blob = TRANSPORT.read_bytes()
    if blob[:8] != b"D935TR01":
        raise AssertionError("transport magic")
    offset = 8 + 32 + 704
    parent = struct.unpack_from("<935H", blob, offset)
    roots = blob[offset + 1870 : offset + 2805]
    depths = blob[offset + 2805 : offset + 3740]
    seed_offset = offset + 3740
    masks = struct.unpack_from("<198I", blob, seed_offset)
    values = struct.unpack_from("<198q", blob, seed_offset + 198 * 4)
    if parent[0] != 65535 or roots[0] != 255 or depths[0] != 0:
        raise AssertionError("path root")
    basis = list(combinations_with_replacement(range(11), 4))
    ordinal = {entry: i for i, entry in enumerate(basis)}
    source_actions = [source.symmetric_action(basis, r, False) for r in range(5)]
    source_blob = SOURCE_ACTION.read_bytes()
    if source_blob[:8] != b"HQ4ACT01":
        raise AssertionError("source action magic")
    source_header = struct.unpack_from("<7I", source_blob, 8)
    if source_header[1:6] != (11, 5, 1001, 66, 10):
        raise AssertionError("source action header")
    position = 8 + 28
    literal_basis = [tuple(source_blob[position + 4 * i : position + 4 * i + 4]) for i in range(1001)]
    if literal_basis != basis:
        raise AssertionError("source basis order")
    position += 1001 * 4 + 66 * 2
    literal_metric = struct.unpack_from("<121b", source_blob, position)
    if tuple(x for row in source.metric() for x in row) != literal_metric:
        raise AssertionError("source metric")
    position += 121
    for action in range(10):
        offsets = struct.unpack_from("<1002I", source_blob, position)
        position += 1002 * 4
        nnz = offsets[-1]
        rows = struct.unpack_from(f"<{nnz}H", source_blob, position)
        position += nnz * 2
        values_action = struct.unpack_from(f"<{nnz}b", source_blob, position)
        position += nnz
        if action >= 5:
            actual = source_actions[action - 5]
            for column in range(1001):
                pinned = {rows[k]: values_action[k] for k in range(offsets[column], offsets[column + 1])}
                if pinned != actual[column]:
                    raise AssertionError("source lowering differs from sealed payload")
    if position >= len(source_blob):
        raise AssertionError("missing source trace block")
    source_paths: dict[int, dict[int, int]] = {0: {ordinal[(0, 0, 0, 0)]: 1}}
    target_paths: dict[int, dict[int, int]] = {0: dict(zip(masks, values))}
    formal_paths: dict[int, dict[int, int]] = {0: transport(target_paths[0])}
    if transport(formal_paths[0]) != target_paths[0]:
        raise AssertionError("Lambda8(C) seed involution")
    weights = [(8, 0, 0, 0, 0)]
    for i in range(1, 935):
        if parent[i] >= i or roots[i] >= 5 or depths[i] != depths[parent[i]] + 1:
            raise AssertionError("path tree drift")
        w = list(weights[parent[i]])
        r = roots[i]
        if r < 4:
            w[r] -= 2
            w[r + 1] += 2
        else:
            w[4] -= 2
        weights.append(tuple(w))

    def source_path(i: int) -> dict[int, int]:
        if i not in source_paths:
            source_paths[i] = source.apply(source_actions[roots[i]], source_path(parent[i]))
        return source_paths[i]

    def target_path(i: int) -> dict[int, int]:
        if i not in target_paths:
            target_paths[i] = target_lower(target_path(parent[i]), roots[i])
        return target_paths[i]

    def formal_path(i: int) -> dict[int, int]:
        if i not in formal_paths:
            formal_paths[i] = formal_lower(formal_path(parent[i]), roots[i])
        return formal_paths[i]

    # q is the pinned inverse-metric quadratic, not the Clifford scalar q.
    q_terms = {(0, 1): 4, (2, 3): -4, (4, 5): 4, (6, 7): -4, (8, 9): 4, (10, 10): -1}
    trace = source.trace_columns(basis, list(combinations_with_replacement(range(11), 2)), source.metric())
    def trace_of(v: dict[int, Fraction]) -> dict[int, Fraction]:
        out: dict[int, Fraction] = {}
        for col, coefficient in v.items():
            for row, value in trace[col].items():
                out[row] = out.get(row, Fraction(0)) + coefficient * value
        return {r: x for r, x in out.items() if x}

    q00 = {ordinal[tuple(sorted((0, 0, a, b)))]: Fraction(c) for (a, b), c in q_terms.items()}
    raw_dual = {ordinal[(0, 0, 0, 1)]: Fraction(1)}
    t_raw, t_q = trace_of(raw_dual), trace_of(q00)
    if set(t_raw) != set(t_q) or len(t_q) != 1:
        raise AssertionError("dual trace channel")
    row = next(iter(t_q))
    correction = -t_raw[row] / t_q[row]
    dual = raw_dual.copy()
    for key, value in q00.items():
        dual[key] = dual.get(key, Fraction(0)) + correction * value
    dual = {r: x for r, x in dual.items() if x}
    if trace_of(dual):
        raise AssertionError("dual STF trace")

    outputs = []
    for v in range(11):
        weight = [6, 0, 0, 0, 0]
        if v == 0:
            weight[0] += 2
        elif v == 1:
            weight[0] -= 2
        elif v < 10:
            weight[v // 2] += 2 if v % 2 == 0 else -2
        ids = [i for i, w in enumerate(weights) if w == tuple(weight)]
        if len(ids) != (5 if v == 1 else 1):
            raise AssertionError("unexpected weight multiplicity")
        desired = dual if v == 1 else {ordinal[tuple(sorted((0, 0, 0, v)))]: Fraction(1)}
        if trace_of(desired):
            raise AssertionError("polarization trace")
        coefficients = solve([source_path(i) for i in ids], desired)
        if any(transport(formal_path(i)) != target_path(i) for i in ids):
            raise AssertionError("independent formal/corrected lowering path disagreement")
        exterior: dict[int, Fraction] = {}
        for i, factor in zip(ids, coefficients):
            for mask, value in target_path(i).items():
                exterior[mask] = exterior.get(mask, Fraction(0)) + 6 * factor * value
        exterior = {m: x for m, x in exterior.items() if x}
        if not exterior:
            raise AssertionError("zero target polarization")
        upper = 8 if v == 0 else (6 if v == 1 else 7)
        if any((mask >> 16).bit_count() != upper or (mask & 0xFFFF).bit_count() != 8 - upper for mask in exterior):
            raise AssertionError("target D half-weight mismatch")
        outputs.append({
            "vector": v,
            "weight_doubled": weight,
            "path_ids": ids,
            "path_depths": [depths[i] for i in ids],
            "path_coefficients": [[c.numerator, c.denominator] for c in coefficients],
            "source_terms": len(desired),
            "target_terms": len(exterior),
            "max_target_numerator_abs": max(abs(x.numerator) for x in exterior.values()),
            "max_target_denominator": max(x.denominator for x in exterior.values()),
            "target": [[mask, x.numerator, x.denominator] for mask, x in sorted(exterior.items())],
        })
    OUT.mkdir(parents=True, exist_ok=True)
    payload = {"schema": "direct-splitting-grade14-null-polarizations-v1", "passed": True,
               "input_sha256": {str(p.relative_to(ROOT)): h for p, h in EXPECTED.items()},
               "dual_harmonic_q00_correction": [correction.numerator, correction.denominator],
               "normalization": "iota_935 = 6 times primitive PBW path map",
               "scope": "eleven exact s^0 exterior8 coefficients only; no Weyl product, constraints, Fhat, or intrinsic lattice",
               "polarizations": outputs}
    data = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode() + b"\n"
    (OUT / "payload.json").write_bytes(data)
    receipt = {"passed": True, "payload_sha256": hashlib.sha256(data).hexdigest(),
               "target_terms": [x["target_terms"] for x in outputs],
               "max_path_depth": max(max(x["path_depths"]) for x in outputs),
               "independent_formal_corrected_path_checks": sum(len(x["path_ids"]) for x in outputs),
               "boundary": payload["scope"]}
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")

    pair_basis = list(combinations_with_replacement(range(11), 2))
    q_pair_columns: list[dict[int, int]] = []
    traced_q_pair_columns: list[dict[int, int]] = []
    for pair in pair_basis:
        quartic: dict[int, int] = {}
        for (a, b), coefficient in q_terms.items():
            key = ordinal[tuple(sorted((a, b, *pair)))]
            quartic[key] = quartic.get(key, 0) + coefficient
        q_pair_columns.append(quartic)
        traced_q_pair_columns.append(trace_of(quartic))

    def harmonic_projection(raw: dict[int, Fraction], weight: tuple[int, ...]) -> dict[int, Fraction]:
        trace_raw = trace_of(raw)
        relevant = [i for i, pair in enumerate(pair_basis) if source.total_weight(pair) == weight]
        if not relevant:
            if trace_raw:
                raise AssertionError("no harmonic correction channel")
            return raw
        corrections = solve([traced_q_pair_columns[i] for i in relevant],
                            {row: -value for row, value in trace_raw.items()})
        output = raw.copy()
        for i, factor in zip(relevant, corrections):
            for row, value in q_pair_columns[i].items():
                output[row] = output.get(row, Fraction(0)) + factor * value
        output = {row: value for row, value in output.items() if value}
        if trace_of(output):
            raise AssertionError("s1 harmonic trace")
        return output

    print(json.dumps(receipt, sort_keys=True))
    all_outputs = {0: outputs}
    order_receipts = {0: receipt}
    for order in (1, 2, 3):
        outputs_order = []
        for v in range(11):
            weight = [2 * (3 - 2 * order), 0, 0, 0, 0]
            if v == 0:
                weight[0] += 2
            elif v == 1:
                weight[0] -= 2
            elif v < 10:
                weight[v // 2] += 2 if v % 2 == 0 else -2
            ids = [i for i, w in enumerate(weights) if w == tuple(weight)]
            if not ids:
                raise AssertionError(f"s{order} weight absent")
            raw_tuple = tuple(sorted((v, *(0 for _ in range(3 - order)), *(1 for _ in range(order)))))
            raw = {ordinal[raw_tuple]: Fraction(1)}
            desired = harmonic_projection(raw, tuple(weight))
            coefficients = solve([source_path(i) for i in ids], desired)
            if any(transport(formal_path(i)) != target_path(i) for i in ids):
                raise AssertionError(f"s{order} formal/corrected path disagreement")
            exterior: dict[int, Fraction] = {}
            scale = 6 * math.comb(3, order)
            for i, factor in zip(ids, coefficients):
                for mask, value in target_path(i).items():
                    exterior[mask] = exterior.get(mask, Fraction(0)) + scale * factor * value
            exterior = {mask: value for mask, value in exterior.items() if value}
            if not exterior:
                raise AssertionError(f"zero s{order} polarization")
            upper = 4 + (3 - 2 * order) + (1 if v == 0 else (-1 if v == 1 else 0))
            if any((mask >> 16).bit_count() != upper or (mask & 0xFFFF).bit_count() != 8 - upper for mask in exterior):
                raise AssertionError(f"s{order} target half-weight")
            outputs_order.append({"vector": v, "weight_doubled": weight, "path_ids": ids,
                                  "path_depths": [depths[i] for i in ids],
                                  "path_coefficients": [[x.numerator, x.denominator] for x in coefficients],
                                  "source_terms": len(desired), "target_terms": len(exterior),
                                  "max_target_numerator_abs": max(abs(x.numerator) for x in exterior.values()),
                                  "max_target_denominator": max(x.denominator for x in exterior.values()),
                                  "target": [[mask, x.numerator, x.denominator] for mask, x in sorted(exterior.items())]})
        payload_order = {"schema": f"direct-splitting-grade14-null-polarizations-s{order}-v1", "passed": True,
                         "input_sha256": {str(p.relative_to(ROOT)): h for p, h in EXPECTED.items()},
                         "normalization": f"{math.comb(3, order)} times iota_935(STF(v x0^{3-order} x1^{order})); iota_935=6 times primitive PBW map",
                         "scope": f"eleven exact formal-t^{order} exterior8 coefficients only; no physical p^2 join, Weyl product, constraints, Fhat, or intrinsic lattice",
                         "polarizations": outputs_order}
        data_order = json.dumps(payload_order, sort_keys=True, separators=(",", ":")).encode() + b"\n"
        (OUT / f"payload-s{order}.json").write_bytes(data_order)
        receipt_order = {"passed": True, "payload_sha256": hashlib.sha256(data_order).hexdigest(),
                         "target_terms": [x["target_terms"] for x in outputs_order],
                         "max_path_depth": max(max(x["path_depths"]) for x in outputs_order),
                         "independent_formal_corrected_path_checks": sum(len(x["path_ids"]) for x in outputs_order),
                         "boundary": payload_order["scope"]}
        (OUT / f"receipt-s{order}.json").write_text(json.dumps(receipt_order, indent=2, sort_keys=True) + "\n")
        all_outputs[order] = outputs_order
        order_receipts[order] = receipt_order
        print(json.dumps(receipt_order, sort_keys=True))

    def as_fraction_map(entry: dict) -> dict[int, Fraction]:
        return {mask: Fraction(num, den) for mask, num, den in entry["target"]}

    overlap_checks = []
    for order in (0, 1, 2):
        w_entry = as_fraction_map(all_outputs[order][1])
        p_entry = as_fraction_map(all_outputs[order + 1][0])
        left = math.comb(3, order + 1)
        right = math.comb(3, order)
        if set(w_entry) != set(p_entry) or any(left * w_entry[m] != right * p_entry[m] for m in w_entry):
            raise AssertionError(f"s{order}/s{order+1} quartic overlap mismatch")
        overlap_checks.append({"orders": [order, order + 1], "tensor_terms": len(w_entry),
                               "identity": f"{left}*L_w[s^{order}]={right}*L_p[s^{order+1}]"})
    overall = {"schema": "direct-splitting-grade14-null-all-polarizations-v1", "passed": True,
               "momentum_curve": "Chevalley p(t)=x0+t*x1; the sealed H4 trace form has g(x0,x1)=1, so g(p(t),p(t))=2t. The physical p^2 normalization and frame join must be fixed separately before treating t as the DVR uniformizer.",
               "total_polarization_columns": 44,
               "distinct_quartic_source_tensors": 41,
               "independent_formal_corrected_path_checks": sum(
                   r["independent_formal_corrected_path_checks"] for r in order_receipts.values()),
               "maximum_primary_path_depth": max(r["max_path_depth"] for r in order_receipts.values()),
               "payload_sha256_by_order": {str(k): order_receipts[k]["payload_sha256"] for k in range(4)},
               "overlap_checks": overlap_checks,
               "boundary": "Full exterior8 coefficient polynomial for L14 on the split null curve, before Weyl reduction. No M_sigma, N_old, Fhat, source intersection, Smith lattice, or low-type result."}
    (OUT / "all-orders-receipt.json").write_text(json.dumps(overall, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"all_orders_passed": True, "distinct_tensors": 41,
                      "overlap_checks": len(overlap_checks)}, sort_keys=True))


if __name__ == "__main__":
    main()
