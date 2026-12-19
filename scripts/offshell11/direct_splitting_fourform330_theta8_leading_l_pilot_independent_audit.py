#!/usr/bin/env python3
"""Full source-column contraction audit for first two theta-eight L coordinates."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as source_api
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
TRANSPORT = BASE / "theta8_leading_transport_k4_126_0_2.json"
PAYLOAD = BASE / "theta8_leading_transport_k4_126_0_2.json.gz"
PRIMARY = BASE / "theta8_leading_l_probe_k4_126_0_2.json"
OUT = BASE / "theta8_leading_l_pilot_independent_audit.json"
TARGETS = (516096, 1468416)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contraction_sign(mask, first, second):
    assert first < second and mask & (1 << first) and mask & (1 << second)
    left = (mask & ((1 << first) - 1)).bit_count()
    right = (mask & ((1 << second) - 1)).bit_count() - 1
    return -1 if (left + right) & 1 else 1


def main():
    receipt = json.loads(TRANSPORT.read_text())
    primary = json.loads(PRIMARY.read_text())
    assert sha(PAYLOAD) == receipt["payload_sha256"]
    with gzip.open(PAYLOAD, "rt") as stream:
        rows = json.load(stream)["rows"]
    g, c, h = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = source_api.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    ext_basis = list(itertools.combinations(range(9), 4))
    ext_index = {value: index for index, value in enumerate(ext_basis)}
    physical_forms = {ext: source_api.vector_transport(ext, "126") for ext in ext_basis}
    gamma_four = {form: jet.matrices(gamma, c, metric, form)[0]
                  for form in itertools.combinations(range(11), 4)}

    all_values = []
    support = []
    for copy in (0, 1):
        full_source = defaultdict(complex)
        for ext in ext_basis:
            paired, inverse_gram = source_api.inverse_form_metric(ext)
            for radical, active, numerator, denominator in rows[ext_index[paired]][copy]:
                mapped = [spinor[0][i] for i in radical] + [spinor[1][i] for i in active]
                labels = [index for index, _ in mapped]
                orientation = source_api.sign(labels)
                assert orientation
                coefficient = complex(inverse_gram * numerator / denominator * orientation)
                for _, phase_pair in mapped:
                    coefficient *= complex(*phase_pair)
                mask = sum(1 << index for index in labels)
                for form, coefficient_form in physical_forms[ext].items():
                    full_source[(form, mask)] += coefficient * coefficient_form
        full_source = {key: value for key, value in full_source.items() if value}
        support.append(len(full_source))
        values = [0j, 0j]
        for (form, mask), coefficient in full_source.items():
            for position, target in enumerate(TARGETS):
                if mask & target != target:
                    continue
                removed = mask ^ target
                if removed.bit_count() != 2:
                    continue
                first = (removed & -removed).bit_length() - 1
                second = (removed ^ (1 << first)).bit_length() - 1
                values[position] += (coefficient * contraction_sign(mask, first, second)
                                     * gamma_four[form][first, second])
        all_values.append(values)
        print(copy, len(full_source), values, flush=True)
    assert support == [5114752, 5635344]
    assert all_values == [[-14720, -26400], [-6400, 89760]]
    determinant = all_values[0][0] * all_values[1][1] - all_values[0][1] * all_values[1][0]
    assert determinant == -1490227200
    producer_values = [[int(cell[0][0] / cell[0][1]) for cell in column]
                       for column in primary["coordinate_values"]]
    assert producer_values == all_values
    report = {
        "schema": "direct-splitting-fourform330-theta8-leading-l-pilot-independent-audit-v1",
        "passed": True,
        "full_source_supports": support,
        "scalar_coordinate_masks": list(TARGETS),
        "scalar_coordinate_values": [[int(z.real) for z in column] for column in all_values],
        "determinant": int(determinant.real),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TRANSPORT, PAYLOAD, PRIMARY)},
        "scope": "Full physical source assembly from two original k4/126 abstract transport columns, followed by independent full-support theta-pair contraction into two scalar target coordinates. This shows unrestricted L rank2 only; projected-D symbol kernel and momentum lift are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
