#!/usr/bin/env python3
"""Bind the degree-14 vector coefficient export to exact DVR jets.

The source export is in the Chevalley null coordinate t with p(t)^2=2t.
This loader never identifies t with the physical invariant s=p^2 implicitly.
It only supplies the exterior-eight symbol; Weyl multiplication and the
M_sigma/N_old/Fhat circuits are separate required adapters.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from dvr_jet_lattice import Jet


ROOT = Path(__file__).resolve().parents[2]
DIRECTORY = ROOT / "results/direct_splitting_grade14_null_polarizations_20261031"
PAYLOADS = ("payload.json", "payload-s1.json", "payload-s2.json", "payload-s3.json")
RECEIPTS = ("receipt.json", "receipt-s1.json", "receipt-s2.json", "receipt-s3.json")
FRAME = ROOT / "results/direct_splitting_grade14_frame_join_20261031/receipt.json"
FRAME_SHA = "c7ed51f46e0abed88ce536a21259881e36e5bd31fa2a9b8526e85c351ea62d26"


def load_symbols(*, physical_s_per_t: Fraction | None = None) -> list[dict[int, Jet]]:
    """Return eleven sparse exterior-eight jets through exact degree three.

    `physical_s_per_t` is s/t. It is deliberately required because the
    Chevalley x1 vector and physical w1 vector have different normalization.
    The caller must separately supply the corresponding vector-basis map.
    """
    if physical_s_per_t is None or not physical_s_per_t:
        raise ValueError("explicit nonzero s/t normalization required")
    t_per_s = 1 / physical_s_per_t
    result: list[dict[int, list[Fraction]]] = [dict() for _ in range(11)]
    for order, (payload_name, receipt_name) in enumerate(zip(PAYLOADS, RECEIPTS)):
        blob = (DIRECTORY / payload_name).read_bytes()
        receipt = json.loads((DIRECTORY / receipt_name).read_text())
        if receipt.get("payload_sha256") != hashlib.sha256(blob).hexdigest() or not receipt.get("passed"):
            raise ValueError(f"unsealed coefficient payload: {payload_name}")
        payload = json.loads(blob)
        if not payload.get("passed") or len(payload.get("polarizations", [])) != 11:
            raise ValueError(f"bad coefficient payload: {payload_name}")
        for vector, item in enumerate(payload["polarizations"]):
            if item["vector"] != vector:
                raise ValueError("vector ordering drift")
            if item["target_terms"] != len(item["target"]):
                raise ValueError("target count drift")
            seen: set[int] = set()
            for mask, numerator, denominator in item["target"]:
                if mask in seen or mask.bit_count() != 8 or denominator <= 0:
                    raise ValueError("noncanonical exterior-eight term")
                seen.add(mask)
                slots = result[vector].setdefault(mask, [Fraction(0)] * 4)
                slots[order] = Fraction(numerator, denominator) * t_per_s ** order
    return [{mask: Jet(tuple(coefficients)) for mask, coefficients in column.items()
             if any(coefficients)} for column in result]


def load_physical_symbols() -> list[dict[int, Jet]]:
    """Return physical (z,v1..v5,w1..w5) columns in s=p^2, before Weyl reduction."""
    blob = FRAME.read_bytes()
    if hashlib.sha256(blob).hexdigest() != FRAME_SHA:
        raise ValueError("physical frame receipt drift")
    frame = json.loads(blob)
    if not frame.get("passed") or frame.get("physical_uniformizer") != "s=p(t)^2=-t":
        raise ValueError("unsealed physical uniformizer")
    indices = frame["physical_index_for_chevalley"]
    signs = frame["physical_sign_for_chevalley"]
    if sorted(indices) != list(range(11)) or len(signs) != 11 or any(abs(x) != 1 for x in signs):
        raise ValueError("invalid signed vector permutation")
    chevalley = load_symbols(physical_s_per_t=Fraction(-1))
    physical: list[dict[int, Jet]] = [{} for _ in range(11)]
    for source, target in enumerate(indices):
        sign = signs[source]
        physical[target] = {mask: value if sign == 1 else -value
                            for mask, value in chevalley[source].items()}
    return physical
