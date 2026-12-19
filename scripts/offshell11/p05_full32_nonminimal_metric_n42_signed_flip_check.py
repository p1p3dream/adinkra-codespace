#!/usr/bin/env python3
"""Audit the sealed N42 reversal and slot signs without rerunning any contraction."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

import p05_full32_nonminimal_metric_n42_reversal as R


def hfile(p):
    with p.open("rb") as f:
        return sha256_file(f)


def sha256_file(f):
    h = sha256()
    while block := f.read(1 << 20):
        h.update(block)
    return h.hexdigest()


def radial_values():
    counts = []
    for n in range(7):
        # C=-(1-x*x) d_x^2+9*x*d_x, on a polynomial in the monomial basis.
        def casimir(f):
            g = [0] * (n + 1)
            for j, a in enumerate(f):
                g[j] += j * (j + 8) * a
                if j >= 2:
                    g[j - 2] -= j * (j - 1) * a
            return g

        f = [0] * n + [1]
        c1 = casimir(f)
        c2 = casimir(c1)
        rhs = sum((-1) ** j * (15 * f[j] - Fraction(128, 99) * c1[j]
                                + Fraction(2, 99) * c2[j]) for j in range(n + 1))
        lhs = sum((-1) ** j * comb(n, j) * comb(6 - n, 4 - j)
                  for j in range(n + 1) if 0 <= 4 - j <= 6 - n)
        assert lhs == rhs
        counts.append(lhs)
    return counts


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workdir", required=True, type=Path)
    root = p.parse_args().workdir
    rec = R.DIR / "p05_full32_nonminimal_metric_n42_reversal-20261203.json"
    digest = hfile(rec)
    assert digest == "665085dd7f7ebf559baf08af22ae5ce42f451c64c2972f8100270be03becf2a0"
    old = json.loads(rec.read_text())
    f = "device_report.json.basis.bin"
    folder = "h_spinor_1760_physical_join_v1"
    basis_hash = hfile(R.A.R / folder / f)
    assert basis_hash == R.A.BINDS[f"{folder}/{f}"]
    gamma = R.A.load(folder, 16392, (11, 32, 32), "i1", b"H1760MJ1", f).astype(np.int64)
    w = gamma[0] @ gamma[2]  # The factor i acts on 12 slots, giving i**12=1.
    eye = np.eye(32, dtype=int)
    assert np.array_equal(w.T @ w, eye) and np.array_equal(w @ w, eye)
    perm = abs(w).argmax(axis=0)
    signs = w[perm, np.arange(32)]
    assert np.all((perm < 16) != (np.arange(32) < 16))
    # These generators give the signed group used for folding, including its
    # diagonal subgroup. Each extra central -1 is trivial on 12 slots.
    for j in range(3, 11):
        g = gamma[2] @ gamma[j]
        assert np.array_equal(w @ g @ w, -g)

    stage = root / "flipped-A2"
    run_id = (stage / "manifest").read_text().splitlines()[1].split()[1]
    a, b = stage / f"run-{run_id}.bin", root / "angular-N42.bin"
    assert hfile(a) == old["stages"]["flipped-A2"]["output_sha256"]
    assert hfile(b) == old["angular_output_sha256"]
    dtype = np.dtype([("key", "<u8"), ("value", "<u4")])
    src, dst = [np.memmap(f, mode="r", dtype=dtype) for f in (a, b)]
    assert len(src) == len(dst) == old["angular_output_terms"]
    keys = np.array(dst["key"])  # Contiguous for binary search.
    assert (keys[1:] > keys[:-1]).all()
    perm_u = perm.astype(np.uint64)
    factor = 2 * pow(99, -1, R.P) % R.P
    for start in range(0, len(src), 40000):
        chunk = src[start:start + 40000]
        k = chunk["key"]
        mask = k & 0xffffffff
        out = np.zeros(len(k), dtype=np.uint64)
        sign = np.ones(len(k), dtype=np.int64)
        # Map all theta bits. For i<j, a reversed pair contributes one minus.
        bits = [(mask >> i) & 1 for i in range(32)]
        for i in range(32):
            out |= bits[i] << perm_u[i]
            if signs[i] < 0:
                sign *= 1 - 2 * bits[i].astype(np.int64)
            for j in range(i + 1, 32):
                if perm[i] > perm[j]:
                    sign *= 1 - 2 * (bits[i] & bits[j]).astype(np.int64)
        lam = np.array([(k >> shift) & 31 for shift in (32, 37, 42)])
        moved = np.sort(perm_u[lam], axis=0)
        for row, shift in enumerate((32, 37, 42)):
            sign *= signs[lam[row]]
            out |= moved[row] << shift
        spec = (k >> 47) & 31
        sign *= signs[spec]
        out |= perm_u[spec] << 47
        idx = np.searchsorted(keys, out)
        assert (idx < len(keys)).all() and np.array_equal(keys[idx], out)
        expect = chunk["value"].astype(np.int64) * sign * factor % R.P
        assert np.array_equal(dst["value"][idx], expect)
    print(json.dumps({
        "N42_scalar_receipt_sha256": digest,
        "basis_sha256": basis_hash,
        "literal_radial_values": radial_values(),
        "slot_permutation": perm.tolist(), "slot_signs_without_i": signs.tolist(),
        "central_phase_on_12_slots": 1, "fold_group_generators_checked": 8,
        "fold_convention": "Conjugation sends each generator to its negative; the central sign cancels on 12 slots. The image need not be refolded to the minimum key.",
        "Bpoly_source_sha256": old["Bpoly_source_sha256"],
        "post_A2_factor": "2/99",
        "flipped_A2_sha256": hfile(a), "angular_output_sha256": hfile(b),
        "verified_angular_terms": len(src),
        "no_casimir_or_cofactor_replay": True
    }, indent=2))


if __name__ == "__main__":
    run()
