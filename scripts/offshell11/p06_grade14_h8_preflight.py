#!/usr/bin/env python3
"""Finite grade-14 height-eight source and correction-size preflight."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_grade18_geometric_stream_rank import rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
HEIGHT = P06 / "actual-image-curvature-fourform-grade14-source-height-inventory.json"
PREV = P06 / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-preflight.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(*weights):
    return tuple(sum(w[j] for w in weights) for j in range(4))


def main():
    full = json.loads(FULL.read_text())
    height = json.loads(HEIGHT.read_text())
    prev = json.loads(PREV.read_text())
    assert full["passed"] and height["passed"] and prev["passed"]
    names = height["by_first_height_lower_bound"]["8"]
    assert names == ["q1-theta16-00100", "q3-theta20-00100", "q5-theta24-00100",
                     "q7-theta28-00100", "q1-theta16-00100-copy1"]
    indices = [full["ordered_columns"].index(name) for name in names]
    assert indices == [0, 2, 4, 6, 8]
    source_ranks = {}
    for branch in ("plus", "minus"):
        basis = prev["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 5
        projection = [[v[i] for v in basis] for i in indices]
        source_ranks[branch] = len(rref(projection, 5)[0])
        assert source_ranks[branch] == 5
    # Every regular source factors through i_p A'=B/2. Lorentz covariance with
    # p(s)=sqrt(s)*boost_s(z) makes each fixed-N block a single s monomial.
    # Hence N -> N+2 raises the height by four, with no same-N higher jet.
    h6_source_blocks = []
    for name, q, degree, leading_N in (
            ("q2-theta18-00010", 2, 14, 6),
            ("q2-theta18-00010-copy1", 2, 14, 6),
            ("q2-theta18-10100", 2, 14, 6),
            ("q4-theta22-00010", 4, 10, 4),
            ("q6-theta26-00010", 6, 6, 2),
            ("q8-theta30-00010", 8, 2, 0)):
        def valuation(N):
            numerator = q - 1 + N - degree // 2
            assert numerator % 2 == 0
            return numerator // 2
        leading_order = valuation(leading_N)
        assert leading_N + 2 * leading_order == 6
        next_N = leading_N + 2
        next_height = next_N + 2 * valuation(next_N) if next_N <= degree else None
        assert next_height is None or next_height == 10
        h6_source_blocks.append({"name": name, "formal_degree": degree,
                                 "leading_radical_degree": leading_N,
                                 "leading_s_order": leading_order,
                                 "next_radical_degree": next_N if next_N <= degree else None,
                                 "next_height": next_height})
    vector = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2),
              (0, 0, 0, 0), (0, 0, 0, -2), (0, 0, -2, 0), (0, -2, 0, 0), (-2, 0, 0, 0)]
    spinor = [tuple(1 if ((i >> (3 - j)) & 1) == 0 else -1 for j in range(4))
              for i in range(16)]
    shapes = {
        "44": [add(*(vector[i] for i in t)) for t in itertools.combinations_with_replacement(range(9), 2)],
        "84": [add(*(vector[i] for i in t)) for t in itertools.combinations(range(9), 3)],
        "128": [add(vector[i], spinor[j]) for i, j in itertools.product(range(9), range(16))],
    }
    target = (3, 3, 3, 1)
    counts = {}
    for degree, expected in ((1, 636), (3, 24484), (5, 186679), (7, 477743)):
        radial = Counter(add(*(spinor[i] for i in t)) for t in itertools.combinations(range(16), degree))
        sector_counts = []
        for left, right in (("44", "44"), ("44", "84"), ("84", "44"),
                            ("84", "84"), ("128", "128")):
            pair = Counter(add(x, y) for x in shapes[left] for y in shapes[right])
            count = sum(multiplicity * radial.get(tuple(target[j] - weight[j] for j in range(4)), 0)
                        for weight, multiplicity in pair.items())
            sector_counts.append(count)
        assert sum(sector_counts) == expected
        counts[str(degree)] = {"radial_words": sum(radial.values()),
                               "raw_sector_counts": sector_counts,
                               "raw_target_weight_columns": expected}
    receipt = {"schema": "p06-grade14-h8-preflight-v1", "passed": True,
               "h8_first_source_names": names,
               "h8_first_source_coordinate_projection_rank_from_five_dimensional_h6_survivor": source_ranks,
               "h6_source_next_block_check": h6_source_blocks,
               "boost_gap_proof": "Every strict regular source is U(i_p A), with i_p A'=B/2. For m=q-1 and formal degree d, covariance under p(s)=sqrt(s)*boost_s(z) gives exactly one monomial s^((m+N-d/2)/2) for each radical N block. Allowed N changes by two, so height h=N+2 ord_s changes by four. No fixed homogeneous h6 channel has a same-N extra-s jet or any h8 contribution.",
               "complete_regular_h7_correction": "N7 + s*N5 + s²*N3 + s³*N1",
               "ambient_raw_type768_weight_counts": counts,
               "h8_target_source_completeness": "The five listed first-h8 channels are the only h8 source channels in this fixed homogeneous strict regular family; h6 channels next contribute at h10 or not at all.",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (FULL, HEIGHT, PREV)},
               "scope": "Exact source-coordinate and raw correction-size preflight only. No h8 target rank, correction-image, selector, grade14 or off-shell verdict."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
