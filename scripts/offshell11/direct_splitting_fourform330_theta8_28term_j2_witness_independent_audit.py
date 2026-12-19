#!/usr/bin/env python3
"""Independent original-transport replay of one failed j2 coordinate."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as source_api
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CANDIDATE = BASE / "theta8_leading_28term_selected_difference.json"
OUT = BASE / "theta8_leading_28term_j2_witness_independent_audit.json"
UNPAIRED = BASE / "theta8_leading_28term_full_j2_cpu.bin"
TARGET = (0, 16, 20715520)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def bit_sign(mask, bit):
    return -1 if (mask & ((1 << bit) - 1)).bit_count() & 1 else 1


def main():
    candidate = json.loads(CANDIDATE.read_text())
    assert candidate["passed"] and len(candidate["coefficients"]) == 28
    weights = {(k, branch, copy): value for k, branch, copy, value in candidate["coefficients"]}
    assert {(branch, copy) for k, branch, copy in weights if k == 3} == {
        ("84p", 1), ("84p", 4), ("84p", 5)}
    a, alpha, target = TARGET
    needed = {target | (1 << beta): (beta, bit_sign(target | (1 << beta), beta))
              for beta in range(32) if not target & (1 << beta)}
    g, c, h = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = source_api.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ matrix @ (-c) for matrix in gamma]
    projector = {}
    bindings = [CANDIDATE]
    contributions = defaultdict(lambda: [Fraction(0), Fraction(0)])
    source_records = 0
    selected_hits = 0
    for path in sorted(BASE.glob("theta8_leading_transport_k3_84_*.json")):
        receipt = json.loads(path.read_text())
        if not receipt.get("passed") or "skipped_by_structural_support" in receipt:
            continue
        relevant = [(local, copy) for local, copy in enumerate(receipt["copies"])
                    if (3, "84p", copy) in weights]
        if not relevant:
            continue
        payload_path = ROOT / receipt["payload"]
        assert sha(payload_path) == receipt["payload_sha256"]
        payload = json.load(gzip.open(payload_path, "rt"))["rows"]
        exts = list(itertools.combinations(range(9), 3))
        index = {ext: i for i, ext in enumerate(exts)}
        for ext in exts:
            paired, gram = source_api.inverse_form_metric(ext)
            forms = source_api.vector_transport(ext, "84p")
            for local, copy in relevant:
                for radical, active, numerator, denominator in payload[index[paired]][local]:
                    source_records += 1
                    mapped = [spinor[0][i] for i in radical] + [spinor[1][i] for i in active]
                    labels = [i for i, value in mapped]
                    orientation = source_api.sign(labels)
                    assert orientation
                    mask = sum(1 << i for i in labels)
                    if mask not in needed:
                        continue
                    beta, derivative_sign = needed[mask]
                    source_phase = (orientation, 0)
                    for _, value in mapped:
                        source_phase = mul(source_phase, value)
                    base = Fraction(gram * numerator * weights[(3, "84p", copy)], denominator)
                    for form, external in forms.items():
                        if form not in projector:
                            four, raw = jet.matrices(gamma, c, metric, form)
                            projected, _ = jet.project(raw, dual_gamma, metric)
                            projector[form] = projected
                        value = projector[form][a][alpha, beta]
                        if not value:
                            continue
                        coeff = mul(mul(source_phase, source_api.gaussian(external)),
                                    source_api.gaussian(value))
                        contributions[copy][0] += base * derivative_sign * coeff[0]
                        contributions[copy][1] += base * derivative_sign * coeff[1]
                        selected_hits += 1
        bindings += [path, payload_path]
        print(path.name, source_records, selected_hits, flush=True)
    # Only three k3 copies have nonzero coefficients. The producer's 6,817,664
    # count includes every k3 copy before this coefficient filter.
    assert source_records == 2420448
    result = [sum(pair[i] for pair in contributions.values()) for i in range(2)]
    print("result", result, flush=True)
    assert result == [Fraction(0), Fraction(0)]
    raw = UNPAIRED.read_bytes()
    assert raw[:8] == b"TH8OUT01"
    count = struct.unpack_from("<Q", raw, 8)[0]
    assert len(raw) == 16 + 24 * count
    key = (a << 37) | (alpha << 32) | target
    lo, hi = 0, count
    while lo < hi:
        mid = (lo + hi) // 2
        current = struct.unpack_from("<Q", raw, 16 + 24 * mid)[0]
        if current < key:
            lo = mid + 1
        else:
            hi = mid
    assert lo < count and struct.unpack_from("<Q", raw, 16 + 24 * lo)[0] == key
    unpaired = struct.unpack_from("<qq", raw, 16 + 24 * lo + 8)
    assert unpaired == (-304128, 0)
    report = {
        "schema": "direct-splitting-fourform330-theta8-28term-j2-witness-independent-audit-v1",
        "passed": True,
        "coordinate": list(TARGET),
        "original_k3_source_records": source_records,
        "selected_action_hits": selected_hits,
        "per_copy": {str(k): [str(v) for v in value] for k, value in contributions.items()},
        "paired_original_transport_result": [str(value) for value in result],
        "unpaired_binary_result": list(unpaired),
        "external_pairing_rule": "Payload coefficient at paired external index (8-i), then inverse Gram coefficient 32/Gram(ext).",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in [*bindings, UNPAIRED]},
        "scope": "One exact j2 coordinate of the fixed 28-term candidate. Paired original transport gives zero, whereas the unpaired physical binary gives -304128. This diagnoses an external dual/primal ABI discrepancy; it does not prove full symbol membership.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
