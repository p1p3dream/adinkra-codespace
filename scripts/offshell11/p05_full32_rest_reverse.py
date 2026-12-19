#!/usr/bin/env python3
"""Literal reverse Clebsch coefficients and ordinary Ward pairing at p=e0."""
import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def build(root):
    docs = root / "docs/11d-offshell-work"
    layouts = json.loads((docs / "P00/legacy-layouts.json").read_text())["formats"]
    forward = docs / "P05/p05_full32_rest_forward-20261202.json"
    f_receipt = json.loads(forward.read_text())
    keys = ("H1760MJ1", "QGAUGEP1", "EQSUSYP1")
    paths = {k: root / layouts[k]["path"] for k in keys}
    hashes = {k: sha(paths[k]) for k in keys}
    assert all(hashes[k] == layouts[k]["sha256"] for k in keys)
    assert all(hashes[k] == f_receipt["input_sha256"][k] for k in keys[:2])
    hashes["forward_receipt"] = sha(forward)

    D, S, B, F = 11, 32, 231, 352
    def archive(key, index, shape, dtype):
        path = paths[key]
        with path.open("rb") as f:
            assert f.read(8) == key.encode()
        offset = layouts[key]["arrays"][index]["offset"]
        return np.memmap(path, mode="r", dtype=dtype, offset=offset, shape=shape)

    g = np.fromfile(paths["H1760MJ1"], dtype="i1", offset=8+2*S*S*8,
                    count=(D+1)*S*S).astype(np.int64).reshape(D+1, S, S)
    J, C = g[0], g[-1]
    assert np.array_equal(C, -J)
    sp = g[1:D]
    Y = sp.reshape(320, S)
    assert np.array_equal(Y.T@Y, 10*np.eye(S, dtype=np.int64))
    lowered = g[:D].copy()
    lowered[0] *= -1
    bf = archive("QGAUGEP1", 0, (S, B, F), "<i4")
    fb6 = archive("QGAUGEP1", 1, (S, F, B), "<i4")
    kb = archive("EQSUSYP1", 0, (B+1, B+1), "<i2")
    kf = archive("EQSUSYP1", 1, (F, F), "<i2")

    pairs = list(combinations_with_replacement(range(D), 2))
    triples = list(combinations(range(D), 3))
    coords = pairs + triples
    keep = [i for i, ax in enumerate(coords) if 0 not in ax]
    removed = [i for i, ax in enumerate(coords) if 0 in ax]
    assert (len(keep), len(removed), len(keep[:55])) == (175, 56, 55)
    rest = set(keep)
    weights = np.array([1 if len(coords[i]) == 3 or coords[i][0] == coords[i][1]
                        else 2 for i in keep], dtype=np.int64)
    traceless_selector = np.r_[[int(i == j) for i,j in (coords[k] for k in keep[:55])],
                               np.zeros(120, dtype=np.int64)]
    trace_quad = np.outer(traceless_selector, traceless_selector)
    expected_gb4 = np.diag(weights) - trace_quad
    expected_gb4[55:,55:] *= 2
    expected_gf = np.eye(F-S, dtype=np.int64)-Y@Y.T
    gb4_raw = -kb[:B,:B].astype(np.int64)
    gb4_raw[len(pairs):] *= 2
    gf_raw = kf.astype(np.int64)
    assert not gb4_raw[removed].any() and not gb4_raw[:,removed].any()
    assert not gf_raw[:S].any() and not gf_raw[:,:S].any()
    gb4 = gb4_raw[np.ix_(keep,keep)]
    gf = gf_raw[S:,S:]
    assert np.array_equal(gb4, expected_gb4) and np.array_equal(gf, expected_gf)

    raw_count = dual_count = fw_count = 0
    ident = np.eye(S, dtype=np.int64)
    for idx, axes in enumerate(coords):
        # Reconstruct the native reverse arrow directly from the bilinears.
        raw = np.zeros((S, D, S), dtype=np.int64)
        if len(axes) == 2:
            i,j = axes
            raw[:,i,:] += C@lowered[j]
            raw[:,j,:] += C@lowered[i]
        else:
            i,j,k = axes
            raw[:,i,:] -= C@lowered[j]@lowered[k]
            raw[:,j,:] += C@lowered[i]@lowered[k]
            raw[:,k,:] -= C@lowered[i]@lowered[j]
        native = bf[:,idx,:].reshape(S,D,S)
        assert np.array_equal(raw, native), axes
        raw_count += native.size
        if idx not in rest:
            assert not fb6[:,S:,idx].any()
            continue
        assert not native[:,0,:].any()
        # E is not normalized: ||E(s)||^2 = 10||s||^2. These are 60 times
        # the actual forward tensors in the vector-spinor coordinate norm.
        if len(axes) == 2:
            i,j = axes
            h = np.zeros((10,10), dtype=np.int64)
            h[i-1,j-1] = h[j-1,i-1] = 1
            tr = int(np.trace(h))
            f_trace = 3 * tr * (sp@J)
            f_rs = -3 * J@np.einsum("ij,jab->iab",10*h-tr*np.eye(10,dtype=np.int64),sp)
            ratio_trace, ratio_rs = 4, 4
            weight = 1 if i == j else 2
        else:
            i,j,k = axes
            slash = g[i]@g[j]@g[k]
            igr = np.zeros((10, S, S), dtype=np.int64)
            for a,b,c,sg in ((i,j,k,1),(j,i,k,-1),(k,i,j,1)):
                igr[a-1] = sg*(g[b]@g[c])
            f_trace = sp @ (J@slash)
            f_rs = 30*(J@igr)+9*f_trace
            ratio_trace, ratio_rs = -18, 2
            weight = 1
        shape = native[:,1:,:].shape
        def fl(a):
            return a.transpose(2,0,1).reshape(shape)
        assert np.array_equal(fl(f_trace+f_rs), 10*fb6[:,S:,idx].reshape(shape))
        fw_count += fl(f_trace).size
        assert np.array_equal(fl(ratio_trace*f_trace+ratio_rs*f_rs),
                              60*weight*native[:,1:,:]), axes
        dual_count += native[:,1:,:].size

    # Check Ward identities on the full gauge-degenerate spaces, not just
    # after taking spatial representatives. 6 and 4 clear FB6 and GB4.
    ward = 0
    for a in range(S):
        lhs = 6*(gb4_raw @ bf[a].astype(np.int64))
        rhs = 4*(fb6[a].T.astype(np.int64) @ gf_raw)
        for t in (1, -1):
            assert np.array_equal(t*t*lhs + ((-t)*t)*rhs, np.zeros_like(lhs))
            assert np.array_equal(((t*t)*rhs - t*t*lhs).T, np.zeros_like(lhs.T))
        assert lhs.any() and not np.array_equal(lhs, -rhs)
        ward += lhs.size
    reverse = []
    ratios = [4,4,-18,2]
    dual_coeffs = ["2","-2","-3/10","1"]
    for i,row in enumerate(f_receipt["channels"]):
        j = i % 4
        assert row["coefficient"] in ("1/2","-1/2","1/60")
        assert Fraction(row["coefficient"])*ratios[j] == Fraction(dual_coeffs[j])
        reverse.append(dict(
            source=row["target"], target=row["source"],
            charge_chirality=-row["charge_chirality"],
            dual_of_forward_channel=row["channel"], coefficient=dual_coeffs[j],
            kinetic_ratio=ratios[j],
        ))
    return {
        "schema":"p05-full32-rest-reverse-v1",
        "scope":"Archived ordinary reverse and Ward pairing on the timelike line. No auxiliary pairing or closure.",
        "input_sha256":hashes,
        "raw_BF_entries_matched":raw_count,
        "spatial_dual_BF_entries_matched":dual_count,
        "spatial_FB6_entries_matched":fw_count,
        "full_raw_Ward_entries_matched_per_block_per_signed_orientation":ward,
        "ward_integer_identity":"6 GB4 BF = 4 FB6^T GF; K_B=t^2 GB4/4, K_F=t GF",
        "duality":"Positive Frobenius on h, ordered wedge norm on A, vector-spinor Euclidean norm; evaluate T at conjugate charge before Hermitian adjoint",
        "ordinary_rest_pairing_weights":{
            "metric_trace":"-9/4","metric_traceless":"1/4","three_form":"1/2",
            "embedded_spinor_trace":"-9","gamma_traceless_vector_spinor":"1",
        },
        "kinetic_entries_matched":[gb4.size,gf.size],
        "channels":reverse,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    print(json.dumps(build(args.root), indent=2, sort_keys=True))
