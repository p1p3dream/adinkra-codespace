#!/usr/bin/env python3
"""Bind complete exact GPU hook verification to the independent rank bounds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import struct

import numpy as np

from verify_first_local_hook_rank import determinant, operands


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def seal(root, kernel_path, dual=False):
    sample = root / ("hook-sample-operands.bin" if dual else "fk-grade-two-hook-operands-20261119.bin")
    full = root / ("hook-full-operands.bin" if dual else "fk-grade-two-hook-full-20261119.bin")
    lift_path = root / ("hook-sample-rational-kernel.json" if dual else "sample-rational-kernel.json")
    sample_receipt = root / ("sampled-hook-rank.json" if dual else "exact-minors.json")
    fourform = root / "conditional-eq40-exclusion.json"
    construction = json.loads(full.with_suffix(".json").read_bytes())
    lift = json.loads(lift_path.read_bytes())
    assert construction["sample_kernel_sha256"] == digest(lift_path)
    assert lift["riemann_basis_sha256"] == digest(kernel_path)
    assert lift["sample_operands_sha256"] == digest(sample)
    assert lift["exact_sample_rank"] == 517 and lift["sample_kernel_dimension"] == 11
    minors = json.loads(sample_receipt.read_bytes())
    assert len(minors) == 3 and all(m["rank_lower_bound"] == 517 and m["determinant_mod_prime"]
                                  and m["operand_sha256"] == digest(sample)
                                  and m["witness_sha256"] == digest(root / f'p{m["prime"]}.minor')
                                  for m in minors)

    _, _, _, so, se, _, labels = operands(sample, sample.with_suffix(".json"), kernel_path)
    raw = full.read_bytes()
    assert raw[:8] == b"FKGRDV01"
    nx, ny, v, spin, h, words, ne, npbw = struct.unpack_from("<8I", raw, 8)
    assert (nx, ny, v, spin, h, words) == (605, 5082, 11, 32, 320, 507)
    take = 40

    def take_array(dtype, count):
        nonlocal take
        out = np.frombuffer(raw, dtype, count, take)
        take += count * 4
        return out

    to = take_array("<u4", (nx + ny) * spin + 1)
    te = take_array("<i4", ne * 2).reshape(ne, 2)
    po = take_array("<u4", words + 1)
    pe = take_array("<i4", npbw * 3).reshape(npbw, 3)
    ks = take_array("<i4", h * spin * v).reshape(h * spin, v)
    assert take == len(raw) and to[0] == po[0] == 0 and to[-1] == ne and po[-1] == npbw
    assert (to[1:] >= to[:-1]).all() and (po[1:] >= po[:-1]).all()
    for row, (degree, flat, mono, scale) in enumerate(labels):
        assert construction["projector_scales"][str(degree)] == scale
        slot = flat + (nx if degree == 5 else 0)
        entries = {}
        for d, c, pbw in pe[po[mono]:po[mono+1]]:
            i = slot * spin + int(d)
            for register, coefficient in te[to[i]:to[i+1]]:
                source = int(register) * spin + int(c)
                entries[source] = entries.get(source, 0) + int(coefficient) * int(pbw)
        assert [(k, value) for k, value in sorted(entries.items()) if value] == list(
            map(tuple, se[so[row]:so[row+1]].tolist()))

    target_shift = lift["column_layout"]["metric_gradient"][0]
    basis_scale = 11 if dual else 9
    assert construction["basis_scale"] == basis_scale
    reconstructed = np.zeros_like(ks)
    for lane, section in enumerate(lift["kernel_vectors_in_declared_registers"]):
        grad = {}
        psi = {}
        for c, a, b in section:
            if c < h * spin:
                assert basis_scale % int(b) == 0
                reconstructed[c, lane] = int(a) * (basis_scale // int(b))
            elif c >= target_shift:
                grad[c-target_shift] = (int(a), int(b))
            else:
                psi[c] = (int(a),int(b))
        assert grad == {lane: (1, 1)}
        if dual:
            assert psi == {lift["column_layout"]["psi_momentum"][0]+lane:
                           (1 if lane==0 else -1,11)}
    assert np.array_equal(reconstructed, ks), "full GPU input differs from exact sample lifts"

    normal = (root / "full-normal.txt").read_bytes()
    for mode in ("replay", "memcheck", "racecheck", "synccheck"):
        assert (root / f"full-{mode}.txt").read_bytes() == normal
    for mode in ("memcheck", "synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (root / f"full-{mode}.log").read_text()
    assert "0 hazards displayed (0 errors, 0 warnings)" in (root / "full-racecheck.log").read_text()
    pattern = r"degree (\d+) rows (\d+) checked (\d+) nonzero (\d+) maxabs (\d+) first (\d+)"
    tally = [list(map(int, match)) for match in re.findall(pattern, normal.decode())]
    expected = [[2, nx, nx*words*v, 0, 0, 2**32-1], [5, ny, ny*words*v, 0, 0, 2**32-1]]
    assert tally == expected
    mutation = [list(map(int, z)) for z in re.findall(pattern, (root / "full-mutation.txt").read_text())]
    assert len(mutation) == 2 and all(a[3] > 0 and a[:3] == b[:3] for a, b in zip(mutation, expected))
    binary_hash, operand_hash = (line.split()[0] for line in (root / "full-run.log").read_text().splitlines()[:2])
    assert re.fullmatch(r"[0-9a-f]{64}", binary_hash) and operand_hash == digest(full)

    supplemental = {}
    if not dual:
        obstruction = json.loads(fourform.read_bytes())
        assert obstruction["basis_sha256"] == digest(lift_path)
        p = obstruction["modular_prime"]
        rows = np.zeros((v, v), dtype=np.int64)
        for i, row in enumerate(obstruction["row_certificate"]):
            for j, value in row["coefficients_scaled_by_432"].items():
                rows[i, int(j)] = value % p
        conditional_det = determinant(rows,p)
        assert conditional_det
        supplemental["conditional_holonomy_eq40_fourform"] = {
            "scope": "Not a physical four-form identification",
            "rank_on_eleven_lifts": v,
            "minor_det_mod_prime": conditional_det,
            "prime": p,
            "certificate_sha256": digest(fourform),
        }
    else:
        supplemental["scale_leg_in_covector_gauge_coordinates"] = "-eta^ab*p_a*xi_b/11"
        supplemental["vertical_kernel_at_first_allowed_order"] = 0

    return {
        "schema": ("11d-dual-typed-first-local-riemann-and-hooks-exact-kernel-v1" if dual
                   else "11d-source-fixed-first-local-riemann-and-hooks-exact-kernel-v1"),
        "scope": ("Dual-typed Riemann and X2/X5 first local gauge grade, not the entire superfield K."
                  if dual else "Frozen lower-spinor Eq. (25) Riemann and Eq. (40) X2/X5 only, at their first possible gauge order."),
        "riemann_first_local_kernel_dimension": 528,
        "independently_verified_hook_rank_lower_bound": 517,
        "joint_riemann_x2_x5_kernel_dimension": 11,
        "metric_gradient_projection": "identity in the emitted basis",
        "complete_exact_integer_hook_checks": sum(e[2] for e in tally),
        "device_build_sha256": binary_hash,
        "full_device_input_sha256": operand_hash,
        "full_to_sample_csr_rows_cross_checked": len(labels),
        "full_modes_byte_identical": ["normal", "replay", "memcheck", "racecheck", "synccheck"],
        "mutation_nonzero_by_hook_degree": {a[0]: a[3] for a in mutation},
        **supplemental,
        "exact_basis_sha256": digest(lift_path),
        "conditional_eulers_or_complete_physical_K_verified": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("riemann_kernel", type=Path)
    parser.add_argument("--dual",action="store_true")
    ns = parser.parse_args()
    print(json.dumps(seal(ns.root, ns.riemann_kernel,ns.dual), indent=2))
