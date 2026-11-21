#!/usr/bin/env python3
"""Recompute one nonzero theta-nine momentum defect from gamma matrices."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta9_residual_probe.json"
PREFLIGHT = BASE / "theta10_lift_preflight.json"
OUT = BASE / "theta9_one_coordinate_independent_audit.json"
SOURCES = [BASE / f"theta8_leading_28term_physical_k{tag}.bin"
           for tag in ("3_84p", "4_126", "4_36", "5_84n")]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_records(path):
    with path.open("rb") as stream:
        assert stream.read(8) == b"TH8PHY01"
        count, = struct.unpack("<Q", stream.read(8))
        seen = 0
        while seen < count:
            blob = stream.read(min(count-seen, 65536)*16)
            assert blob and len(blob)%16 == 0
            yield from struct.iter_unpack("<IIii", blob)
            seen += len(blob)//16
        assert stream.read(1) == b""


def main():
    primary = json.loads(PRIMARY.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    assert primary["passed"] and preflight["passed"]
    a, alpha, target, expected_real, expected_imag = primary["first_nonzero"]
    assert (a, alpha, target) == (7, 1, 2894069783)
    gamma0, c, h = scalar.frame()
    gamma = [gamma0[1]+gamma0[6], gamma0[1]-gamma0[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@matrix@(-c) for matrix in gamma]
    paction = {rho: (beta, sign) for beta, rho, sign in
               preflight["momentum_term_active_spinor_entries"]}
    assert len(paction) == 16
    direct_momentum = c @ gamma0[1]
    direct_entries = {(rho, beta, int(direct_momentum[beta, rho]))
                      for beta in range(32) for rho in range(32)
                      if direct_momentum[beta, rho]}
    assert direct_entries == {(rho, beta, sign)
                              for rho, (beta, sign) in paction.items()}
    # Build only the selected projected W320 coordinate from raw gamma data,
    # without the producer's binary action table.
    form_ids = list(itertools.combinations(range(11), 4))
    action = {}
    for formid, form in enumerate(form_ids):
        _, raw = jet.matrices(gamma, c, metric, form)
        projected, _ = jet.project(raw, dual, metric)
        for rho, (beta, psign) in paction.items():
            if not(target >> rho & 1):
                continue
            value = complex(projected[a][alpha, beta])
            if value:
                source_mask = target ^ (1 << rho)
                wedge_sign = -1 if (source_mask & ((1 << rho)-1)).bit_count() & 1 else 1
                action[formid, source_mask] = action.get((formid, source_mask), 0) + psign*wedge_sign*value
    action = {key:value for key,value in action.items() if value}
    result = 0j
    records = 0
    hits = 0
    mutation = None
    for path in SOURCES:
        for formid, mask, real, imag in source_records(path):
            value = action.get((formid, mask), 0)
            if value:
                result += complex(real, imag)*value
                hits += 1
                if mutation is None:
                    mutation = value
            records += 1
    assert records == 24411536 and hits > 0 and mutation
    assert result == complex(expected_real, expected_imag)
    report = {
        "schema": "direct-splitting-fourform330-theta9-one-coordinate-independent-audit-v1",
        "passed": True,
        "coordinate": [a, alpha, target],
        "exact_value": [int(result.real), int(result.imag)],
        "first_contributing_record_plus_one_mutation_delta": [int(mutation.real), int(mutation.imag)],
        "physical_records": records,
        "action_source_keys": len(action),
        "contributing_records": hits,
        "momentum_action_rederived_from_charge_gamma": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in [PRIMARY, PREFLIGHT, *SOURCES]},
        "scope": "One exact nonzero momentum defect of the fixed theta-eight p=0 source, using gamma-generated projected action and all physical records. This only requires a theta-ten correction; it does not obstruct a lift.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
