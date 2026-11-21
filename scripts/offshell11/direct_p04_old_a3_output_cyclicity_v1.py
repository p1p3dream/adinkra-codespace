#!/usr/bin/env python3
"""Certify cyclicity of one spatial three-form-spinor output basis row."""

import hashlib
import itertools
import json
from collections import deque
from pathlib import Path

from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "old_a3_spatial_output_cyclicity_v1.json"
TRIPLE = (3, 4, 5)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    spatial = set(range(1, 11))
    chosen = set(TRIPLE)
    stabilizer = [(a, b) for a, b in itertools.combinations(range(1, 11), 2)
                  if {a, b} <= chosen or {a, b} <= spatial - chosen]
    assert len(stabilizer) == 3 + 21 == 24
    actions = {(a, b): product(gate.G[a], gate.G[b])
               for a, b in stabilizer}
    spinor_paths = {0: []}
    queue = deque([0])
    while queue:
        spinor = queue.popleft()
        for pair, action in actions.items():
            target, sign = action[spinor]
            assert sign in (-1, 1)
            if target not in spinor_paths:
                spinor_paths[target] = spinor_paths[spinor] + [list(pair)]
                queue.append(target)
    assert set(spinor_paths) == set(range(32))
    triple_paths = {TRIPLE: []}
    queue = deque([TRIPLE])
    while queue:
        triple = queue.popleft()
        for removed in triple:
            for added in spatial - set(triple):
                target = tuple(sorted((set(triple) - {removed}) | {added}))
                if target not in triple_paths:
                    triple_paths[target] = triple_paths[triple] + [[removed, added]]
                    queue.append(target)
    assert len(triple_paths) == 120
    # Each replacement is induced by an SO(10) coordinate-plane rotation.
    # Its spinor action is invertible, so a full spinor fiber over the seed
    # triple transports to a full fiber over every reached triple.
    receipt = {
        "schema": "direct-p04-old-a3-spatial-output-cyclicity-v1",
        "passed": True,
        "seed_triple": list(TRIPLE),
        "seed_spinor": 0,
        "stabilizer_lie_generator_count": len(stabilizer),
        "stabilizer_spinor_basis_states_reached": len(spinor_paths),
        "max_stabilizer_path_length": max(map(len, spinor_paths.values())),
        "spinor_paths": {str(spinor): path for spinor, path in spinor_paths.items()},
        "spatial_three_form_triples_reached": len(triple_paths),
        "max_triple_replacement_path_length": max(map(len, triple_paths.values())),
        "triple_paths": {str(triple): path for triple, path in triple_paths.items()},
        "conditional_consequence": "The seed output row is cyclic in the 3840-dimensional spatial three-form-spinor target under Spin(10). For an exactly Spin(10)-equivariant residual map on an invariant input subspace, vanishing at this row on the entire input subspace implies vanishing on every spatial A3 output row. This receipt does not itself certify residual-map covariance or invariance of a coordinate-selected gauge subset.",
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (Path(gate.__file__), Path(__file__))
        },
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(stabilizer), len(spinor_paths), len(triple_paths))


if __name__ == "__main__":
    main()
