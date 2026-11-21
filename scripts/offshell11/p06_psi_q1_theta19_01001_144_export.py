#!/usr/bin/env python3
"""Export exact theta19 01001 source vectors for both transverse 144 highest types."""

import hashlib
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
SOURCE = OUT / "actual-image-psi-q1-theta19-01001-two-seeds.bin"
blob = SOURCE.read_bytes()
assert blob[:8] == b"P06PS191" and struct.unpack_from("<I", blob, 8)[0] == 2
position = 12
seeds = []
for _ in range(2):
    n = struct.unpack_from("<I", blob, position)[0]
    position += 4
    seed = dict(struct.unpack_from("<Iq", blob, position + 12 * i) for i in range(n))
    position += 12 * n
    assert len(seed) == n
    seeds.append(seed)
assert position == len(blob)


def weight(i):
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


spin_weights = [weight(i) for i in range(32)]
lookup = {w: i for i, w in enumerate(spin_weights)}
steps = {}
for root in range(5):
    for direction in (-1, 1):
        delta = [0] * 5
        delta[root] += 2 * direction
        if root < 4:
            delta[root + 1] -= 2 * direction
        steps[root, direction] = [
            lookup.get(tuple(spin_weights[i][a] + delta[a] for a in range(5)))
            for i in range(32)
        ]


def act(state, root, direction):
    result = defaultdict(int)
    step = steps[root, direction]
    for mask, coefficient in state.items():
        active = mask
        while active:
            bit = (active & -active).bit_length() - 1
            active &= active - 1
            to = step[bit]
            if to is None or mask >> to & 1:
                continue
            low, high = sorted((bit, to))
            between = mask & (((1 << high) - 1) ^ ((1 << (low + 1)) - 1))
            result[mask ^ (1 << bit) ^ (1 << to)] += coefficient * (-1 if between.bit_count() & 1 else 1)
    return {mask: value for mask, value in result.items() if value}


def extra_d5_raise(state):
    # E_(e4+e5) is proportional to [E4,[E4,E3]].
    result = defaultdict(int)
    terms = (
        (1, (3, 4, 4)),
        (-2, (4, 3, 4)),
        (1, (4, 4, 3)),
    )
    for scale, word in terms:
        current = state
        for root in word:
            current = act(current, root, 1)
        for mask, coefficient in current.items():
            result[mask] += scale * coefficient
    return {mask: value for mask, value in result.items() if value}


def mask_weight(mask):
    result = [0] * 5
    for index in range(32):
        if mask >> index & 1:
            for axis in range(5):
                result[axis] += spin_weights[index][axis]
    return tuple(result)


RECIPES = {
    "plus": {
        "paths": [(1, 2, 3, 4), (1, 2, 4, 3), (1, 4, 3, 2), (4, 3, 2, 1)],
        "coefficients": [-4, 3, -2, 1],
        "weight": (3, 1, 1, 1, 1),
        "magic": b"P06P144+",
        "abstract_projector_ratio": [2, 9],
    },
    "minus": {
        "paths": [(1, 2, 3, 4, 4), (1, 2, 4, 3, 4), (1, 4, 3, 2, 4), (4, 3, 2, 1, 4)],
        "coefficients": [1, 6, -4, 2],
        "weight": (3, 1, 1, 1, -1),
        "magic": b"P06P144-",
        "abstract_projector_ratio": [-1, 9],
    },
}

for chirality, recipe in RECIPES.items():
    paths = recipe["paths"]
    remaining = Counter()
    for path in paths:
        for length in range(1, len(path) + 1):
            remaining[path[:length]] += 1
    outputs = []
    for seed in seeds:
        cache = {(): seed}
        combined = defaultdict(int)
        used = remaining.copy()
        for path, factor in zip(paths, recipe["coefficients"]):
            for length in range(1, len(path) + 1):
                prefix = path[:length]
                if prefix not in cache:
                    cache[prefix] = act(cache[prefix[:-1]], prefix[-1], -1)
            for mask, coefficient in cache[path].items():
                combined[mask] += factor * coefficient
            for length in range(len(path), 0, -1):
                prefix = path[:length]
                used[prefix] -= 1
                if not used[prefix]:
                    del cache[prefix]
        output = {mask: value for mask, value in combined.items() if value}
        assert output and all(mask.bit_count() == 19 and mask_weight(mask) == recipe["weight"] for mask in output)
        assert all(not act(output, root, 1) for root in range(4))
        assert not extra_d5_raise(output)
        outputs.append(output)
    # A mask supported only in one output proves rank two.
    witness = next(((mask, value) for mask, value in outputs[0].items() if not outputs[1].get(mask)), None)
    assert witness is not None
    payload = bytearray(recipe["magic"] + struct.pack("<I", 2))
    for output in outputs:
        payload.extend(struct.pack("<I", len(output)))
        for mask, value in sorted(output.items()):
            assert -(1 << 63) <= value < (1 << 63)
            payload.extend(struct.pack("<Iq", mask, value))
    payload = bytes(payload)
    name = f"actual-image-psi-q1-theta19-01001-144{chirality}-two-copy"
    (OUT / f"{name}.bin").write_bytes(payload)
    report = {
        "schema": f"p06-psi-q1-theta19-01001-144{chirality}-two-copy-v1",
        "source_payload_sha256": hashlib.sha256(blob).hexdigest(),
        "lowering_paths_left_to_right": [list(path) for path in paths],
        "path_coefficients": recipe["coefficients"],
        "target_weight_doubled": list(recipe["weight"]),
        "target_support": [len(output) for output in outputs],
        "d5_raising_checks_per_copy": 5,
        "rank_two_witness": {"mask": witness[0], "copy1": witness[1], "copy2": 0},
        "abstract_projector_ratio": recipe["abstract_projector_ratio"],
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "Exact 01001 theta19 source highest vectors on one transverse Spin10 144 chirality, up to a common nonzero projector normalization. No M/N, Fhat or null physical test.",
    }
    (OUT / f"{name}.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
