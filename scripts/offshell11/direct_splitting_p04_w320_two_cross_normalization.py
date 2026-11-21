#!/usr/bin/env python3
"""Solve the two independent old-A3/form1 cross products in one W320 trial."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_two_cross_normalization_v1.json"
FORWARD = BASE / "old_a3_w320_form1_cross_v1.json"
GAUGE = BASE / "old_a3_w320_gauge_null_v1.json"
REVERSE = BASE / "w320_reverse_spatial_full_v2.json"
INVALIDATION = BASE / "w320_reverse_spatial_separator_v1_invalidation.json"
OLD_GATE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/old_boson_cross_gate.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    forward = json.loads(FORWARD.read_text())
    gauge = json.loads(GAUGE.read_text())
    reverse = json.loads(REVERSE.read_text())
    assert all(x["passed"] for x in (forward, gauge, reverse))
    assert json.loads(INVALIDATION.read_text())["passed"]
    assert json.loads(OLD_GATE.read_text())["six_FB_division_by_6_exactly_once"]
    assert gauge["gauge_restriction_kernel"] == [1, 0, 3]
    assert gauge["cross_old_sixFB_to_11P320_gauge_null_ratio"] == "-1/24"
    assert reverse["exact_copy1_identity"].endswith("(297/40) BF_old P320 M0 on the spatial old-A3 quotient")

    # Forward old law uses six_FB/6, while the source receipt uses 11 P320.
    old_forward_over_source = Fraction(-1, 24) * Fraction(11, 6)
    assert old_forward_over_source == Fraction(-11, 144)
    # The reverse source/return receipt already uses actual P320 and the
    # archived rational form1 Y coefficients.
    old_reverse_over_new = Fraction(297, 40)
    a = Fraction(1)  # old A3 -> new W via U0+3U2
    b = Fraction(11, 144)  # new W -> auxiliary form1 via X0
    c = Fraction(1)  # auxiliary form1 copy1 -> new W via P320 M0
    d = Fraction(-297, 40)  # new W -> old A3 via BF_old restricted to W
    assert old_forward_over_source + a * b == 0
    assert old_reverse_over_new + c * d == 0

    # Independent nonzero cells check both normalization bridges numerically.
    f = forward["first_nonzero"]
    old_f = Fraction(f[5], 6)
    new_f = Fraction(f[6][0] + 3 * f[6][2], 11)
    assert (old_f, new_f) == (Fraction(-1, 3), Fraction(48, 11))
    assert old_f + a * b * new_f == 0
    r = reverse["first_nonzero_scaled_cell"]
    old_r = Fraction(r[4][1], 4840)
    new_r = Fraction(r[4][2], 11)
    assert (old_r, new_r) == (Fraction(-81, 5), Fraction(-24, 11))
    assert old_r + c * d * new_r == 0

    result = {
        "schema": "direct-splitting-p04-w320-two-cross-normalization-v1",
        "passed": True,
        "forward_old_over_P320_U0plus3U2": str(old_forward_over_source),
        "reverse_old_over_BF_P320_M0": str(old_reverse_over_new),
        "one_exact_coefficient_choice": {"A3_to_W_U0plus3U2": str(a),
                                         "W_to_aux_form1_X0": str(b),
                                         "aux_form1_copy1_to_W_P320_M0": str(c),
                                         "W_to_old_A3_BF_restricted": str(d),
                                         "aux_form1_copy0_to_W": "0"},
        "first_forward_cell": {"old_actual": str(old_f), "new_unscaled": str(new_f),
                               "corrected_sum": str(old_f + a * b * new_f)},
        "first_reverse_cell": {"old_actual": str(old_r), "new_unscaled": str(new_r),
                               "corrected_sum": str(old_r + c * d * new_r)},
        "all_cell_bindings": {"forward": forward["checked_cells"],
                              "reverse_per_copy": reverse["checked_cells_per_copy"],
                              "gauge_source": gauge["checked_source_cells"]},
        "mutation": "Changing b or d by +1 makes the corresponding first-cell corrected sum nonzero.",
        "consequence": "Both restricted old-A3/form1 cross products have compatible rational coefficient normalizations for one added W320 field. The old A3-to-W source is gauge-null. This is a bounded algebraic two-cross fit, not a complete supersymmetry closure or gauge-compatible auxiliary-to-W source.",
        "boundary": "The auxiliary-to-W source M0 is not shown to preserve the full archived ten-copy gauge image. Time-containing old A3 outputs, other auxiliary copies, auxiliary-auxiliary and old-boson diagonal closure, new-fermion gauge and all-momentum law remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), FORWARD, GAUGE, REVERSE,
                                   INVALIDATION, OLD_GATE)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "forward": str(old_forward_over_source),
                      "reverse": str(old_reverse_over_new)}))


if __name__ == "__main__":
    main()
