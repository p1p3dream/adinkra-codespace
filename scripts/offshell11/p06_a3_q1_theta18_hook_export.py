#!/usr/bin/env python3
"""Apply the exact abstract hook PBW expression to the saved theta18 seed."""

import hashlib
import json
import struct
from collections import Counter, defaultdict
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = ROOT / "docs/11d-offshell-work/P06"
TARGET = (4, 2, 2, 0, 0)
RECIPE = json.loads((OUT / "actual-image-a3-q1-hook-gauge-pbw.json").read_text())


def weight(i):
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


half = []
for offset in (0, 16):
    sw = [weight(i) for i in range(offset, offset + 16)]
    values = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        prior = values[mask & (mask - 1)]
        values[mask] = tuple(prior[a] + sw[bit][a] for a in range(5))
    half.append(values)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[(mask.bit_count(), w)].append(mask)
masks = []
for left, w in enumerate(half[0]):
    need = tuple(TARGET[a] - w[a] for a in range(5))
    masks.extend(left | (r << 16) for r in right.get((18 - left.bit_count(), need), []))
masks.sort()
assert len(masks) == 181748 and len(set(masks)) == len(masks)
fixture = BASE / "level18_10100_highest_weight_kernel.i16le"
raw = fixture.read_bytes()
assert len(raw) == 2 * len(masks)
values = struct.unpack(f"<{len(masks)}h", raw)
seed = {mask: value for mask, value in zip(masks, values) if value}
assert seed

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


assert all(not act(seed, root, 1) for root in range(5))
paths = [(tuple(word), numerator, denominator) for word, numerator, denominator in RECIPE["pbw_expression"]]
denominator = lcm(*(item[2] for item in paths))
remaining = Counter()
for path, _, _ in paths:
    for depth in range(1, len(path) + 1):
        remaining[path[:depth]] += 1
cache = {(): seed}
image = defaultdict(int)
max_state_support = len(seed)
max_cached_terms = len(seed)
for path, numerator, divisor in paths:
    for depth in range(1, len(path) + 1):
        prefix = path[:depth]
        if prefix not in cache:
            cache[prefix] = act(cache[prefix[:-1]], prefix[-1], -1)
            assert cache[prefix]
            max_state_support = max(max_state_support, len(cache[prefix]))
    scale = numerator * (denominator // divisor)
    for mask, coefficient in cache[path].items():
        image[mask] += scale * coefficient
    for depth in range(len(path), 0, -1):
        prefix = path[:depth]
        remaining[prefix] -= 1
        if not remaining[prefix]:
            del cache[prefix]
    max_cached_terms = max(max_cached_terms, sum(len(state) for state in cache.values()))
image = {mask: coefficient for mask, coefficient in image.items() if coefficient}
assert image and all(mask.bit_count() == 18 for mask in image)
assert all(-(1 << 63) <= coefficient < (1 << 63) for coefficient in image.values())

payload = bytearray(b"P06Q1H2!" + struct.pack("<Iq", len(image), denominator))
for mask, coefficient in sorted(image.items()):
    payload.extend(struct.pack("<Iq", mask, coefficient))
payload = bytes(payload)
(OUT / "actual-image-a3-q1-theta18-hook-gauge-highest.bin").write_bytes(payload)
report = {
    "schema": "p06-a3-q1-theta18-hook-gauge-export-v1",
    "source_fixture": str(fixture.relative_to(ROOT)),
    "fixture_sha256": hashlib.sha256(raw).hexdigest(),
    "recipe_sha256": hashlib.sha256((OUT / "actual-image-a3-q1-hook-gauge-pbw.json").read_bytes()).hexdigest(),
    "highest_weight_doubled": list(TARGET),
    "highest_support": len(seed),
    "source_raising_checks": 5,
    "target_weight_doubled": [2, 2, 0, 0, 0],
    "target_support": len(image),
    "target_denominator": denominator,
    "target_max_abs_numerator": max(map(abs, image.values())),
    "pbw_paths": len(paths),
    "maximum_intermediate_support": max_state_support,
    "maximum_post_path_cache_terms": max_cached_terms,
    "payload_sha256": hashlib.sha256(payload).hexdigest(),
    "scope": "Exact theta18 hook source for the projected p=z, gauge-highest A3 tensor. No M/N, Fhat or physical-null test.",
}
(OUT / "actual-image-a3-q1-theta18-hook-gauge-highest.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, indent=2, sort_keys=True))

recipe_t = json.loads((OUT / "actual-image-a3-q1-hook-transverse-pbw.json").read_text())
paths_t = [(tuple(word), numerator, divisor) for word, numerator, divisor in recipe_t["pbw_expression"]]
denominator_t = lcm(*(item[2] for item in paths_t))
remaining_t = Counter()
for path, _, _ in paths_t:
    for depth in range(1, len(path) + 1):
        remaining_t[path[:depth]] += 1
cache_t = {(): seed}
image_t = defaultdict(int)
for path, numerator, divisor in paths_t:
    for depth in range(1, len(path) + 1):
        prefix = path[:depth]
        if prefix not in cache_t:
            cache_t[prefix] = act(cache_t[prefix[:-1]], prefix[-1], -1)
            assert cache_t[prefix]
    scale = numerator * (denominator_t // divisor)
    for mask, coefficient in cache_t[path].items():
        image_t[mask] += scale * coefficient
    for depth in range(len(path), 0, -1):
        prefix = path[:depth]
        remaining_t[prefix] -= 1
        if not remaining_t[prefix]:
            del cache_t[prefix]
image_t = {mask: coefficient for mask, coefficient in image_t.items() if coefficient}
assert image_t and all(mask.bit_count() == 18 for mask in image_t)
assert all(-(1 << 63) <= coefficient < (1 << 63) for coefficient in image_t.values())
payload_t = bytearray(b"P06Q1T2!" + struct.pack("<Iq", len(image_t), denominator_t))
for mask, coefficient in sorted(image_t.items()):
    payload_t.extend(struct.pack("<Iq", mask, coefficient))
payload_t = bytes(payload_t)
(OUT / "actual-image-a3-q1-theta18-hook-transverse-highest.bin").write_bytes(payload_t)
report_t = {
    "schema": "p06-a3-q1-theta18-hook-transverse-export-v1",
    "source_fixture": str(fixture.relative_to(ROOT)),
    "fixture_sha256": hashlib.sha256(raw).hexdigest(),
    "recipe_sha256": hashlib.sha256((OUT / "actual-image-a3-q1-hook-transverse-pbw.json").read_bytes()).hexdigest(),
    "highest_weight_doubled": list(TARGET),
    "highest_support": len(seed),
    "source_raising_checks": 5,
    "target_weight_doubled": [2, 2, 2, 0, 0],
    "target_support": len(image_t),
    "target_denominator": denominator_t,
    "target_max_abs_numerator": max(map(abs, image_t.values())),
    "pbw_paths": len(paths_t),
    "payload_sha256": hashlib.sha256(payload_t).hexdigest(),
    "scope": "Exact theta18 hook source for p=z and transverse-highest A3 tensor. No M/N, Fhat or physical-null test.",
}
(OUT / "actual-image-a3-q1-theta18-hook-transverse-highest.json").write_text(json.dumps(report_t, indent=2, sort_keys=True) + "\n")
print(json.dumps(report_t, indent=2, sort_keys=True))
