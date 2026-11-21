#!/usr/bin/env python3
"""Authenticate the origin PBW30/31 rank and replay literal source columns."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import struct

from compile_high_frame_first_momentum_head import SIG, assemble
from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from seal_frozen_frame29_top_form import insert
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import ALL, scaled_add


def digest(raw):
    return sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("matrices", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--holes", type=int, choices=(4, 5), default=5)
    a = p.parse_args()
    source_pbw = 32 - a.holes
    output_pbw = source_pbw + 3
    pair_length = a.holes - 3
    r, matrices = a.results, a.matrices
    base = r / "physical-fk-pure-primitive-source-20261119"
    inputs = {k: (base / v).read_bytes() for k, v in {
        "charge": "null-clifford-section-complete-fixture.json",
        "metric": "null-metric-clifford-fixture.json", "plan": "strict-A3-formal-plan.bin",
    }.items()}
    hashes = {k: digest(v) for k, v in inputs.items()}
    cl, mt = (json.loads(inputs[k]) for k in ("charge", "metric"))
    files = {
        "metric_adjoint": r / "physical-fk-frame28-literal-first-lift-20261120/first-uncurled-reduction-sealed.json",
        "literal_H29_head": r / "physical-fk-frozen-frame29-top-form-20261120/sealed.json",
        "strict_target": r / "physical-fk-frozen-uniform-curled-image-20261120/strict-target-sealed.json",
    }
    other = {k: v.read_bytes() for k, v in files.items()}
    check = {k: json.loads(v) for k, v in other.items()}
    assert check["metric_adjoint"]["compact_metric"]["partial_transpose_identity_cells"] == 11**2*32**2
    assert check["literal_H29_head"]["zero_order_metric_and_gravitino_vanish_on_witness"]
    assert set(map(int, check["strict_target"]["explicit_gravity_gauge_residual_terms_by_axis"])) == set(range(11))
    gamma = cl["gamma_columns"]
    for s in range(32):
        assert t_gamma(gamma, w_metric(gamma, {(0, s): 1})) == {(0, s): 11}
        for i in range(11):
            u = {(1 << i, s): 1}
            lhs = t_gamma(gamma, t_gamma(gamma, cliff_wedge(gamma, cliff_wedge(gamma, u))))
            rhs = {(1 << i, s): 144}
            scaled_add(rhs, w_metric(gamma, t_gamma(gamma, u)), 36)
            assert lhs == rhs

    rows_here = set()
    reports = []
    scale_controls = 0
    for sector in range(32):
        stem = f"sector-{sector:02}-p257"
        manifest, operand, result = ((matrices / f"{stem}.{suffix}").read_bytes()
                                     for suffix in ("json", "coo", "rank.json"))
        m, rank = json.loads(manifest), json.loads(result)
        assert m["input_sha256"] == hashes and m["sector"] == sector
        assert m["matrix_sha256"] == digest(operand)
        assert m["prime"] == rank["prime"] == 257
        assert m["schema"] == f"11d-frozen-origin-H{source_pbw}-metric-zero-packets-v1"
        assert m["rows"] == m["touched_rows"] == rank["rows"]
        assert 0 < rank["rank"] <= rank["rows"]
        assert m["columns"] == rank["columns"] == len(m["source_columns"])
        assert all(k < 320 for _, packet in m["source_columns"] for k, _ in packet)
        labels = [tuple(l) for l in m["row_labels"]]
        assert len(labels) == m["rows"] == len(set(labels))
        assert rows_here.isdisjoint(labels)
        rows_here.update(labels)
        magic, nnz = struct.unpack_from("<8sQ", operand)
        assert magic == b"FKRCOO01" and nnz == m["nnz"] == (len(operand)-16)//8

        # Independent direct ordered literal replay of a nontrivial witness
        # per sector, preferring a witness using the typed scale if present.
        c = max(range(m["columns"]), key=lambda j: (
            any(k >= 320 for k, _ in m["source_columns"][j][1]),
            len(m["source_columns"][j][1])))
        rest, coords = m["source_columns"][c]
        assert rest.bit_count() == source_pbw
        h = [[rest, j, n, 1] for j, n in coords if j < 320]
        den, metric16, form, _, _ = assemble(cl, mt, inputs["plan"], h, max_order=0)
        assert den == 1
        for j, n in coords:
            if j < 320:
                continue
            word, sign = insert(j-320, rest)
            assert sign
            scale_controls += 1
            for i, sig in enumerate(SIG):
                add(metric16, (0, word, i, i), 16*n*sig)
        assert not metric16
        reconstructed = {}
        for (order, word, mask), v in form.items():
            if order:
                continue  # The raw direct compiler also lists explicit pD terms.
            assert word.bit_count() == output_pbw
            holes = tuple(h for h in range(32) if not word >> h & 1)
            assert len(holes) == pair_length
            if v % 257:
                reconstructed[*holes, mask] = v % 257
        actual = {}
        prev = -1
        for (code,) in struct.iter_unpack("<Q", operand[16:]):
            loc, v = code >> 16, code & 65535
            assert prev < loc and 0 < v < 257
            prev = loc
            j, i = divmod(loc, m["rows"])
            assert j < m["columns"]
            if j == c:
                actual[labels[i]] = v
        assert actual and actual == reconstructed
        reports.append({
            "sector": sector, "rank": rank["rank"], "rows": m["rows"], "columns": m["columns"], "nnz": nnz,
            "independent_sample_index": c, "independent_sample_nonzeros": len(actual),
            "solve_event_seconds": rank["solve_event_seconds"],
            "sha256": {"manifest": digest(manifest), "COO": digest(operand), "rank": digest(result)},
        })
    expected = {(*holes, sum(1 << a for a in form)) for holes in combinations(range(32), pair_length)
                for form in combinations(range(11), 3)}
    assert rows_here == expected and len(expected) == comb(32, pair_length)*comb(11, 3)
    floor = sum(x["rank"] for x in reports)
    assert len(expected)-int(a.holes == 5) <= floor <= len(expected)
    receipt = {
        "schema": f"11d-frozen-origin-H{source_pbw}-metric-zero-form-image-bound-v1",
        "input_sha256": hashes | {k: digest(v) for k, v in other.items()},
        "sectors": reports,
        "characteristic_zero_rank_lower_bound": floor,
        "characteristic_zero_cokernel_dimension_upper_bound": len(expected)-floor,
        "independent_typed_scale_control_terms": scale_controls,
        "metric_positive_bounds_complement_2_and_4": [32-2*k for k in (2, 4)],
        "scope": ("The zeroth-momentum PBW30 form image from H27 at exactly zero literal metric "
                  "has codimension at most one, so there is no covariant first-order top-form "
                  "obstruction. The generic off-shell gauge arrow is not included."
                  if a.holes == 5 else
                  "The zeroth-momentum PBW31 form image from H28 at exactly zero literal metric "
                  "has full rank. There are no scale columns. This is a last-band symbol "
                  "calculation, not the generic off-shell gauge arrow."),
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print("Verified at least", floor, "characteristic-zero directions across 32 CUDA ranks.",
          "Independent exact raw-plan controls:", len(reports))


if __name__ == "__main__":
    main()
