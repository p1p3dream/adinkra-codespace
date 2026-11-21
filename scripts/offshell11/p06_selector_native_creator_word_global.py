#!/usr/bin/env python3
"""Verify native split creator-word normalization on every occupation state."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_grade14_strict_source_b8_probe as native

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-selector-native-creator-word-global.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    identity = [(generator, 1) for generator in range(32)]
    actions = 0
    for active in range(256):
        for radical in range(256):
            state, coefficient = 0, 1
            for bit in range(7, -1, -1):
                if radical >> bit & 1:
                    state, step = native.act_word(1 << (15 - bit), state, identity)
                    coefficient *= step
                    actions += 1
            for bit in range(7, -1, -1):
                if active >> bit & 1:
                    state, step = native.act_word(1 << (16 + 15 - bit), state, identity)
                    coefficient *= step
                    actions += 1
            count = radical.bit_count()
            expected = -1 if (count * (count + 1) // 2) & 1 else 1
            assert state == (active << 8) | radical
            assert coefficient == expected
    receipt = {
        "schema": "p06-selector-native-creator-word-global-v1",
        "passed": True,
        "split_occupation_states_checked": 1 << 16,
        "native_creator_actions_checked": actions,
        "creator_order": "descending radical bit, then descending active bit",
        "exact_coefficient": "(-1)^(|R|(|R|+1)/2)",
        "scope": "Global native creator-word normalization. Together with the common annihilator vacuum and Clifford anticommutation relations, this identifies the U_phys intertwiner on every state. It is not an image or selector certificate.",
        "input_sha256": {str(Path(native.__file__).relative_to(ROOT)): sha(Path(native.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), actions)


if __name__ == "__main__":
    main()
