#!/usr/bin/env python3
"""Independent physical44 free-pair normalization for all abstract Sym2 monomials."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n2-metric44-free-normalization-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pair_index = metric.pair_index()
    count = 0
    for u, v in itertools.combinations_with_replacement(range(9), 2):
        direct = defaultdict(complex)
        symmetric = defaultdict(complex)
        for (a, x), (b, y) in itertools.product(
                physical.vector_numerators(u), physical.vector_numerators(v)):
            pair = tuple(sorted((a, b)))
            if pair in pair_index:
                direct[pair_index[pair]] += (2 if a == b else 1) * x * y
            symmetric[(a, b)] += x * y
            symmetric[(b, a)] += x * y
        expected = {pair_index[key]: value for key, value in symmetric.items()
                    if key in pair_index and value}
        assert {key: value for key, value in direct.items() if value} == expected
        count += 1
    receipt = {
        "schema": "p06-selector-n2-metric44-free-normalization-audit-v1",
        "passed": True,
        "abstract_sym2_monomials_checked": count,
        "free_pair_count": len(pair_index),
        "normalization": "ordered Cartesian products: diagonal coefficient 2xy, offdiagonal coefficient xy per product",
        "scope": "Exact physical44 free-coordinate normalization canary for the N2/N3 raw source row screens. It does not check full Fhat or selector.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (Path(physical.__file__), Path(metric.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), count)


if __name__ == "__main__":
    main()
