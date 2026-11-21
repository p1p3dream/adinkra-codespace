#!/usr/bin/env python3
"""Exact unit-Fock charge support for the coupled scalar-image rank gate."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_charge_preflight_v1.json"
FILTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    filtered = json.loads(FILTER.read_text())
    assert filtered["passed"]
    assert filtered["full_operator_nonzero_edges_by_absolute_charge"] == {"6": 720}
    charges = [fock.charge(state) for state in range(1 << 16)]
    sector_sizes = Counter(charges)
    assert sector_sizes[6] == sector_sizes[-6] == 120
    shift_counts = Counter()
    actions = 0
    for generator in range(32):
        shifts = set()
        for state in range(1 << 16):
            coefficient, target = fock.generator_action(generator, state)
            if not coefficient:
                continue
            shift = charges[target] - charges[state]
            assert shift in (-1, 1)
            shifts.add(shift)
            shift_counts[str(shift)] += 1
            actions += 1
        assert len(shifts) == 1
    assert actions == 32 * (1 << 15)
    assert shift_counts == {"-1": 524288, "1": 524288}
    pair_shifts = {-2, 0, 2}
    source_charges = sorted(
        charge for charge in sector_sizes
        if any(charge + shift in (-6, 6) for shift in pair_shifts)
    )
    assert source_charges == [-8, -6, -4, 4, 6, 8]
    relevant_fock_states = sum(sector_sizes[charge] for charge in source_charges)
    assert relevant_fock_states == 3882
    # A wrong one-derivative charge step would admit the adjacent odd sectors.
    wrong_source_charges = sorted(
        charge for charge in sector_sizes
        if any(charge + shift in (-6, 6) for shift in (-1, 0, 1))
    )
    assert wrong_source_charges != source_charges
    report = {
        "schema": "coupled-vector-320-unit-charge-preflight-v1",
        "passed": True,
        "unit_fock_generator_actions_checked": actions,
        "one_generator_charge_shift_counts": dict(sorted(shift_counts.items())),
        "full_Fhat_output_charges": [-6, 6],
        "two_D_L330_possible_charge_shifts": sorted(pair_shifts),
        "necessary_source_charges_for_nonzero_Fhat_L330": source_charges,
        "relevant_fock_states": relevant_fock_states,
        "fourform_plus_vector_external_dimension": 341,
        "fourform_direct_readout_coordinates": 330 * relevant_fock_states,
        "coupled_source_coordinates_at_readout_relevant_charges": 341 * relevant_fock_states,
        "wrong_one_D_shift_mutation_detected": True,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FILTER, Path(fock.__file__), Path(__file__))
        },
        "boundary": "Necessary unit-momentum support of the Fhat L330 readout only. Omitted source charges can still cancel coupled-equation rows. This is not a closed source-kernel truncation, augmented-rank result, near-null lattice, or off-shell theorem.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "source_charges": source_charges,
        "relevant_fock_states": relevant_fock_states,
        "actions_checked": actions,
    }))


if __name__ == "__main__":
    main()
