#!/usr/bin/env python3
"""Export q2 inert 01001 and 11001 transverse 144 highest source vectors."""

import hashlib
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step
from p06_psi_q2_theta21_30001_gauge_export import (
    fifth_d5_raise, opposite_source, path_image,
)


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
ABSTRACT = BASE / "actual-image-psi-q2-inert-abstract-144.json"
SEEDS = BASE / "actual-image-psi-q2-theta21-inert-lefschetz-seeds.json"
OUT = BASE / "actual-image-psi-q2-theta21-inert-144-sources.json"


def load(path, digest):
    blob = path.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == digest
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    state = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))
    assert len(state) == n
    return state


def save(path, state):
    blob = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        assert -(1 << 63) <= value < (1 << 63)
        blob.extend(struct.pack("<Iq", mask, value))
    path.write_bytes(blob)
    return hashlib.sha256(blob).hexdigest()


def checked(state, chirality):
    weight = (3, 1, 1, 1, 1 if chirality == "plus" else -1)
    assert state and all(mask.bit_count() == 21 and
                         tuple(sum(WEIGHTS[bit][axis] for bit in range(32)
                                   if mask >> bit & 1) for axis in range(5)) == weight
                         for mask in state)
    assert all(not source_step(state, root, True) for root in range(4))
    assert not fifth_d5_raise(state, source_step)


def main():
    abstract_blob = ABSTRACT.read_bytes()
    abstract = json.loads(abstract_blob)
    assert abstract["schema"] == "p06-psi-q2-inert-abstract-144-v1"
    seed_blob = SEEDS.read_bytes()
    seeds = json.loads(seed_blob)
    assert seeds["schema"] == "p06-psi-q2-theta21-inert-lefschetz-seeds-v1"
    outputs = []
    for label in ("01001", "11001"):
        recipe = abstract["targets"][label]
        assert recipe["field_central_z2_v1_e0_coefficient"] != 0
        paths = [(tuple(item["word"]), item["coefficient"])
                 for item in recipe["paths_left_to_right"]]
        sources = ([seeds["theta21_01001_output"]] if label == "01001"
                   else seeds["theta21_11001_output"])
        states = []
        for copy, item in enumerate(sources, 1):
            seed = load(ROOT / item["path"], item["sha256"])
            plus, maximum_cache = path_image(seed, paths, source_step)
            checked(plus, "plus")
            # The gauge helper is -w5. A q2 transverse 144 input instead
            # transforms by +w5 because it contains two momentum factors.
            minus = {mask: -value for mask, value in opposite_source(plus).items()}
            checked(minus, "minus")
            for chirality, state in (("plus", plus), ("minus", minus)):
                target = BASE / f"actual-image-psi-q2-theta21-{label}-144{chirality}-copy{copy}.bin"
                digest = save(target, state)
                outputs.append({
                    "label": label, "copy": copy, "chirality": chirality,
                    "path": str(target.relative_to(ROOT)), "sha256": digest,
                    "support": len(state), "max_abs": max(map(abs, state.values())),
                    "first_coordinate": list(min(state.items())),
                    "maximum_cached_terms": maximum_cache,
                })
            states.append(plus)
        if len(states) == 2:
            one_sided = next(((mask, value) for mask, value in states[0].items()
                              if not states[1].get(mask)), None)
            assert one_sided is not None
    report = {
        "schema": "p06-psi-q2-theta21-inert-144-sources-v1", "passed": True,
        "abstract_recipe_sha256": hashlib.sha256(abstract_blob).hexdigest(),
        "seed_receipt_sha256": hashlib.sha256(seed_blob).hexdigest(),
        "field_central_nonzero": {label: abstract["targets"][label]["field_central_z2_v1_e0_coefficient"]
                                  for label in ("01001", "11001")},
        "normalization": "Each output is the exact PBW descendant of its listed theta21 highest seed. Its absolute q2 field-projector scale is free and nonzero; the 144-minus source is +w5 of 144-plus.",
        "output": outputs,
        "scope": "Three gauge-inert q2 transverse 144 source maps, both chiralities. No M/N, Fhat, or full320 result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
