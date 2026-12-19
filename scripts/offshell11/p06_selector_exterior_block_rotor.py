#!/usr/bin/env python3
"""Sparse exterior action of the 16 disjoint two-mode Spin-rotor blocks."""
from __future__ import annotations

from collections import defaultdict


def transform(source: dict[int, int], rotor) -> dict[int, int]:
    """Return Λ(rotor) source, without the common 2^(-degree/2) factor."""
    assert source
    degree = next(iter(source)).bit_count()
    assert all(mask.bit_count() == degree for mask in source)
    for i in range(16):
        j = i + 16
        assert rotor[i, i] == rotor[j, j] == 1
        b = int(rotor[i, j])
        c = int(rotor[j, i])
        assert b in (-1, 1) and c == -b
        assert all(rotor[k, i] == 0 for k in range(32) if k not in (i, j))
        assert all(rotor[k, j] == 0 for k in range(32) if k not in (i, j))
        output = defaultdict(int)
        low = 1 << i
        high = 1 << j
        middle = ((1 << j) - 1) ^ ((1 << (i + 1)) - 1)
        for mask, value in source.items():
            has_low = bool(mask & low)
            has_high = bool(mask & high)
            if has_low and has_high:
                output[mask] += 2 * value
            elif not has_low and not has_high:
                output[mask] += value
            else:
                output[mask] += value
                moved = mask ^ low ^ high
                crossing = -1 if (mask & middle).bit_count() & 1 else 1
                output[moved] += (c if has_low else b) * crossing * value
        source = {mask: value for mask, value in output.items() if value}
    return source
