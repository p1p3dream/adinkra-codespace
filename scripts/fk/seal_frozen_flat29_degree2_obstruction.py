#!/usr/bin/env python3
"""Independent modular minor and exact rank upper bound for the PBW29 gauge lift."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import SPIN, VECTOR, exterior, tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load, put, sh


def pivot_minor(source, row_ids, p):
    buf = source[row_ids].astype(np.int32, copy=True)
    used = 0
    selected_columns = []
    for k in range(buf.shape[1]):
        may = np.flatnonzero(buf[used:, k])
        if not may.size:
            continue
        i = used+int(may[0])
        buf[[used, i]] = buf[[i, used]]
        row_ids[[used, i]] = row_ids[[i, used]]
        pivot = int(buf[used, k])
        buf[used, k:] = buf[used, k:]*pow(pivot, -1, p) % p
        buf[used+1:, k:] = (buf[used+1:, k:]-buf[used+1:, k, None]*buf[used, k:]) % p
        selected_columns.append(k)
        used += 1
    return row_ids[:used], selected_columns


def determinant(block, prime):
    a = [list(map(int, x)) for x in block]
    d = 1
    for j in range(len(a)):
        k = next(k for k in range(j, len(a)) if a[k][j])
        if k != j:
            a[j], a[k] = a[k], a[j]
            d = -d
        pivot = a[j][j]
        d = d*pivot % prime
        for k in range(j+1, len(a)):
            scale = a[k][j]*pow(pivot, -1, prime) % prime
            if scale:
                a[k] = [(x-scale*y) % prime for x, y in zip(a[k], a[j], strict=True)]
    return d % prime


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("gauge_seal", type=Path)
    p.add_argument("--matrices", type=Path, help="Directory containing the extracted coeff and augmented payloads")
    a = p.parse_args()
    root = a.root
    data = load(root/"classification.json")
    assert data["strict_quadratic_dimension"] == 128128
    layout = load(root/"anchor/layout.json")
    assert layout["source_anchor_width"] == 190 and layout["maximum_source_momentum_degree"] == 2
    assert sh(root/"anchor/exact-leading-sources.npz") == load(root/"anchor/exact-leading-sources.json")["source_sha256"]
    witness = load(a.gauge_seal)
    assert "gauge" in witness["schema"]

    wt = tuple(layout["highest_weight"])
    weights = [donor(tensor(exterior(SPIN, 3+2*d), Counter(VECTOR)), d).get(wt, 0) for d in range(2)]
    assert weights == [0, 4]    # ξ: exterior 29 at d=0, exterior 27 at d=1
    # The already checked K_vec has the literal symmetric metric gradient
    # and zero A3. Its four covariants map injectively into the tested source.
    upper = 190-sum(weights)

    d = root/"literal-degree2"
    files = d if a.matrices is None else a.matrices
    dense = load(d/"dense-inputs.json")
    device = load(d/"band-device.json")
    header = load(root/"initial-literal-stage.json")
    assert header["anchor_sha256"] == sh(root/"anchor/layout.json")
    assert device["input_sha256"] == sh(root/"initial-literal-stage.json")
    assert dense["source_row_sha256"] == device["output_sha256"]
    assert header["A3"] == {"A23": 78364, "A25": 21267, "A27": 1701, "A29": 19}
    assert header["metric"] == {"Metric25": 12269, "Metric27": 599, "Metric29": 1}
    assert [dense["rows"], dense["columns"], dense["prime"]] == [114220, 190, 257]
    for name, goal in (("coeff", upper), ("augmented", upper+1)):
        g = load(d/("literal-"+name+"-rank.json"))
        assert g["rank"] == goal and g["rows"] == dense["rows"] and g["prime"] == dense["prime"]
        assert sh(files/(name+".u16c")) == dense["files"][name+".u16c"]
    n, m, q = dense["columns"], dense["rows"], dense["prime"]
    co = np.memmap(files/"coeff.u16c", mode="r", dtype="<u2", shape=(n, m)).T
    aug = np.memmap(files/"augmented.u16c", mode="r", dtype="<u2", shape=(n+1, m)).T
    assert np.array_equal(co, aug[:, :n])
    assert np.max(aug) < q
    rhs = np.flatnonzero(aug[:, -1])
    assert len(rhs) > 0
    rng = np.random.default_rng(21929)
    for s in (4096, 16384, m):
        # Force inclusion of every literal nonzero target row in the sample.
        take = np.unique(np.r_[rhs, rng.choice(m, s, replace=False)]).astype(np.int32)
        rows, cols = pivot_minor(aug, take, q)
        if len(cols) == upper+1:
            break
    assert len(cols) == upper+1 and cols[-1] == n
    mat = aug[np.ix_(rows, cols)]
    det = determinant(mat, q)
    assert det
    out = {
        "schema": "11d-flat-pbw29-exact-no-lift-through-source-degree-two-v1",
        "verified_gauge_source_multiplicity_by_parameter_momentum_degree": weights,
        "characteristic_zero_coefficient_rank_exact": upper,
        "characteristic_zero_augmented_rank_exact": upper+1,
        "minor_prime": q, "minor_gaussian_embedding": device["imag"],
        "independent_augmented_minor": {"rows": rows.tolist(), "columns": cols, "determinant": det},
        "verified_upper_bound_reason": "Four injective Lorentz-covariant vector gauges at momentum degree one "
                                       "land entirely in the tested source and have zero A3 and quotient metric.",
        "source_hom_dimension": n, "all_literal_rows": m,
        "minimum_possible_source_momentum_degree_for_this_irrep": 3,
        "input_sha256": {"classification": sh(root/"classification.json"), "layout": sh(root/"anchor/layout.json"),
                         "exact_integer_basis": sh(root/"anchor/exact-leading-sources.npz"),
                         "gauge": sh(a.gauge_seal), "literal_stage": sh(root/"initial-literal-stage.json"),
                         "device": sh(d/"band-device.json"), "dense": sh(d/"dense-inputs.json")},
        "scope": "Full characteristic-zero exclusion through source momentum degree two on the exact shell. "
                 "No exclusion of the higher-degree frozen source or independent K is asserted.",
    }
    put(d/"sealed.json", out)
    print("Exact rank 186 vs 187 across all", m, "literal rows; augmented minor =", det, "modulo", q)


if __name__ == "__main__":
    main()
