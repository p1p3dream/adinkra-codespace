#!/usr/bin/env python3
"""All-momentum exact comparison of mixed U with archived old FB metric map."""
from __future__ import annotations

import hashlib
import itertools
import json
import mmap
import struct
from pathlib import Path

from p04_aux330_composition_screen import ETA
from p04_new_fermion320_cross_slice import inclusion
import p04_new_fermion320_six_clebsch as w320
import p04_new_fermion32_320_mixed_gauge as mixed

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
LAYOUT_PATH = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOURCE_RECEIPT = BASE / "new_fermion32_320_mixed_gauge.json"
OUT = BASE / "new_fermion32_320_duplicate_identity.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source_receipt = json.loads(SOURCE_RECEIPT.read_text())
    assert source_receipt["passed"]
    assert source_receipt["coefficient_vector"] == ["1/2", "1/2", "-1/2", "0", "1/22"]
    layout = json.loads(LAYOUT_PATH.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "six_FB")
    metric_axes = list(itertools.combinations_with_replacement(range(11), 2))
    checked = 0
    actual_nonzero = 0
    gauge_term_nonzero = 0
    mutation_detected = False
    with source.open("rb") as file:
        data = mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)
        for momentum in range(11):
            for boson, axes in enumerate(metric_axes):
                tensor = w320.seed("metric", axes)
                trace = sum(ETA[a] * value for (a, b), value in tensor.items() if a == b)
                for charge in range(32):
                    projected = [w320.projected_vector("metric", k, axes,
                                                       momentum, charge)
                                 for k in range(3)]
                    spinor = mixed.source32(1, tensor, momentum, charge)
                    included = inclusion([spinor.get(i, 0) for i in range(32)], w320.G)
                    for v in range(11):
                        for s in range(32):
                            # U22=22 U_mixed, six=6 FB_old. Thus multiplying
                            # U_mixed+FB_old by 66 gives 3 U22+11 six.
                            u22 = (projected[0][32 * v + s]
                                   + projected[1][32 * v + s]
                                   - projected[2][32 * v + s]
                                   + included[v][s])
                            index = (((momentum * 32 + charge) * 352
                                      + 32 * v + s) * 231 + boson)
                            six = struct.unpack_from("<i", data,
                                                     offset + 4 * index)[0]
                            lhs = 3 * u22 + 11 * six
                            rhs = 33 * trace * int(v == momentum and s == charge)
                            checked += 1
                            actual_nonzero += bool(lhs)
                            gauge_term_nonzero += bool(rhs)
                            assert lhs == rhs, (momentum, boson, axes, charge,
                                                v, s, lhs, rhs)
                            if trace and v == momentum and s == charge:
                                mutation_detected |= lhs != 0
        data.close()
    assert checked == 11 * 66 * 32 * 352
    assert actual_nonzero == gauge_term_nonzero == 11 * 11 * 32
    assert mutation_detected
    result = {
        "passed": True,
        "identity": "U_mixed(p,h,epsilon) = -FB_old(p,h,epsilon) + (1/2) p tensor (tr_eta h) epsilon",
        "proof": "Exact equality on all eleven momentum coordinate basis vectors; both sides are homogeneous linear in p, so equality holds for arbitrary p without a Lorentz-orbit extrapolation.",
        "normalization": "U22=22 U_mixed; archived six_FB=6 FB_old; integer check 3 U22+11 six_FB=33 p tensor tr_eta(h)epsilon",
        "momentum_axes": 11,
        "metric_basis_columns": 66,
        "charge_spinors": 32,
        "vector_spinor_rows": 352,
        "exact_cells": checked,
        "lhs_nonzero_cells": actual_nonzero,
        "gauge_term_nonzero_cells": gauge_term_nonzero,
        "trace_term_deletion_mutation_detected": mutation_detected,
        "threeform_source": "U_mixed is set to zero on the old threeform source; the identity here is only the metric source sector.",
        "consequence": "Modulo old Kpsi, the metric-source mixed U is exactly the negative archived old FB map. The positive form11 cross-cell repair is therefore a duplicate old-gravitino channel on this sector, not a new metric Clebsch class.",
        "scope": "Global polynomial identity for old metric B-to-W map after diagonal embedding. It does not prove that the full corrected block complex splits, that the duplicate is contractible, or that all other Q blocks close.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (SOURCE_RECEIPT, LAYOUT_PATH, source,
                                       ROOT / "scripts/offshell11/p04_new_fermion320_six_clebsch.py",
                                       ROOT / "scripts/offshell11/p04_new_fermion32_320_mixed_gauge.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, actual_nonzero)


if __name__ == "__main__":
    main()
