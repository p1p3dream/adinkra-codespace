#!/usr/bin/env python3
"""Convert the exact Chevalley quartic t-series to physical p(s) coefficients."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_grade14_null_polarizations_20261031"
FRAME = ROOT / "results/direct_splitting_grade14_frame_join_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_grade14_physical_series_20261031"
SOURCE_RECEIPT_SHA = "2e35c81cdfb630e9ecea688327b83d0537995f60df2a0c9d092b3a9c9a436d77"
FRAME_RECEIPT_SHA = "c7ed51f46e0abed88ce536a21259881e36e5bd31fa2a9b8526e85c351ea62d26"


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def payload_path(order: int) -> Path:
    return SOURCE / ("payload.json" if order == 0 else f"payload-s{order}.json")


def coefficient_map(entry: dict) -> dict[int, Fraction]:
    return {mask: Fraction(numerator, denominator) for mask, numerator, denominator in entry["target"]}


def main() -> None:
    source_blob = (SOURCE / "all-orders-receipt.json").read_bytes()
    frame_blob = FRAME.read_bytes()
    if sha(source_blob) != SOURCE_RECEIPT_SHA or sha(frame_blob) != FRAME_RECEIPT_SHA:
        raise AssertionError("bound source/frame receipt drift")
    source_receipt = json.loads(source_blob)
    frame = json.loads(frame_blob)
    if not source_receipt.get("passed") or not frame.get("passed"):
        raise AssertionError("input gate not passed")
    if frame.get("physical_uniformizer") != "s=p(t)^2=-t":
        raise AssertionError("uniformizer join drift")
    indices = frame["physical_index_for_chevalley"]
    signs = frame["physical_sign_for_chevalley"]
    if sorted(indices) != list(range(11)) or any(abs(sign) != 1 for sign in signs):
        raise AssertionError("invalid signed permutation")
    OUT.mkdir(parents=True, exist_ok=True)
    outputs: dict[int, list[dict]] = {}
    output_hashes: dict[str, str] = {}
    for order in range(4):
        path = payload_path(order)
        blob = path.read_bytes()
        if sha(blob) != source_receipt["payload_sha256_by_order"][str(order)]:
            raise AssertionError(f"source payload drift: {order}")
        payload = json.loads(blob)
        if not payload.get("passed") or len(payload["polarizations"]) != 11:
            raise AssertionError("source payload shape")
        physical: list[dict | None] = [None] * 11
        for i, entry in enumerate(payload["polarizations"]):
            if entry["vector"] != i:
                raise AssertionError("source column order")
            factor = signs[i] * ((-1) ** order)
            target = [
                [mask, factor * numerator, denominator]
                for mask, numerator, denominator in entry["target"]
            ]
            physical[indices[i]] = {
                "physical_vector": frame["physical_order"][indices[i]],
                "physical_vector_index": indices[i],
                "chevalley_vector_index": i,
                "conversion_sign": factor,
                "target_terms": len(target),
                "target": target,
            }
        if any(item is None for item in physical):
            raise AssertionError("incomplete physical vector order")
        physical_columns = [item for item in physical if item is not None]
        outputs[order] = physical_columns
        adapted = {
            "schema": "direct-splitting-grade14-physical-s-series-v1",
            "passed": True,
            "order_in_s": order,
            "momentum_curve": "p(s)=v1+s*w1; s=p(s)^2",
            "physical_vector_order": frame["physical_order"],
            "source_payload_sha256": sha(blob),
            "frame_receipt_sha256": FRAME_RECEIPT_SHA,
            "columns": physical_columns,
            "boundary": "Exact exterior8 coefficient frame conversion only; no Weyl product, M_sigma, N_old, Fhat, or intrinsic lattice.",
        }
        result = json.dumps(adapted, sort_keys=True, separators=(",", ":")).encode() + b"\n"
        (OUT / f"payload-s{order}.json").write_bytes(result)
        output_hashes[str(order)] = sha(result)

    overlaps = []
    for order in (0, 1, 2):
        w = coefficient_map(outputs[order][6])
        v = coefficient_map(outputs[order + 1][1])
        from math import comb
        left, right = comb(3, order + 1), comb(3, order)
        if set(w) != set(v) or any(left * w[mask] != right * v[mask] for mask in w):
            raise AssertionError("physical longitudinal overlap mismatch")
        overlaps.append({"orders": [order, order + 1], "terms": len(w),
                         "identity": f"{left}*L_w1[s^{order}]={right}*L_v1[s^{order+1}]"})
    receipt = {
        "schema": "direct-splitting-grade14-physical-s-series-receipt-v1",
        "passed": True,
        "input_source_receipt_sha256": SOURCE_RECEIPT_SHA,
        "input_frame_receipt_sha256": FRAME_RECEIPT_SHA,
        "output_payload_sha256_by_order": output_hashes,
        "columns": 44,
        "distinct_harmonic_quartics": 41,
        "physical_longitudinal_overlap_checks": overlaps,
        "boundary": "Complete exact physical-frame exterior8 coefficient series for L14 only. No Weyl reduction, source constraints, Fhat composition or intrinsic low-type result.",
    }
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "output_hashes": output_hashes,
                      "receipt": str((OUT / "receipt.json").relative_to(ROOT))}, sort_keys=True))


if __name__ == "__main__":
    main()
