#!/usr/bin/env python3
"""Memory-bounded field-side PBW path basis for the grade-six 50100 channel."""

import hashlib
import itertools
import json
from pathlib import Path

from p06_grade18_q4_20010_longitudinal_export import field_step, fifth
from p06_grade20_q3_20100_pbw_paths import independent

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade6-q6-50100-field-path-preflight-v1.json"
TARGET = (5, 5, 5, 5, 5)


def main():
    assert not OUT.exists()
    seed = {((0, 0, 0, 0, 0), (0, 1, 2)): 1}
    assert all(not field_step(seed, root, True) for root in range(5))
    previous = {(0,) * 5: [((), seed)]}
    profile = []
    for depth in range(1, sum(TARGET) + 1):
        current = {}
        for counts in itertools.product(*(range(x + 1) for x in TARGET)):
            if sum(counts) != depth:
                continue
            pivots, accepted = {}, []
            for root in range(5):
                if counts[root] == 0:
                    continue
                prior = list(counts)
                prior[root] -= 1
                for path, state in previous.get(tuple(prior), []):
                    lowered = field_step(state, root, False)
                    if lowered and independent(lowered, pivots):
                        accepted.append((path + (root,), lowered))
            if accepted:
                current[counts] = accepted
        row = {"depth": depth, "weight_nodes": len(current),
               "accepted_paths": sum(map(len, current.values())),
               "max_state_terms": max((len(state) for values in current.values()
                                      for _, state in values), default=0)}
        profile.append(row)
        print(depth, row["weight_nodes"], row["accepted_paths"], row["max_state_terms"], flush=True)
        previous = current
    final = previous[TARGET]
    assert final
    images = [[field_step(state, root, True) for _, state in final]
              for root in range(4)]
    images.append([fifth(state, field_step) for _, state in final])
    pivots = {}
    row_count = 0
    for block in images:
        for key in sorted(set().union(*(set(state) for state in block))):
            row = {i: state.get(key, 0) for i, state in enumerate(block)
                   if state.get(key, 0)}
            row_count += 1
            independent(row, pivots)
    rank = len(pivots)
    assert rank == len(final) - 1
    report = {"schema": "p06-grade6-q6-50100-field-path-preflight-v1",
              "passed": True, "highest_seed": {"symmetric": [0]*5, "wedge": [0,1,2]},
              "lowering_counts": list(TARGET), "path_profile": profile,
              "final_path_count": len(final), "final_paths": [list(path) for path, _ in final],
              "D5_raising_rows": row_count, "D5_raising_rank_mod_65521": rank,
              "scope": "Memory-bounded modular field-side PBW basis and one-dimensional D5-highest nullity for 50100. Exact kernel coefficients, physical field pairing, theta18 source descendant, cyclic payload and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(), len(final), rank)


if __name__ == "__main__":
    main()
