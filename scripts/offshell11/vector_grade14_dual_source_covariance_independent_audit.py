#!/usr/bin/env python3
"""Independent exact Spin(9) check of the final H-ordered dual source."""

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_grade14_hframe_k9n2_dual_20261031/source.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_dual_source_covariance_independent_audit_20261031/receipt.json"
SOURCE_SHA = "f79978327163431cfddfa675fbbfe4fa38a1ef3ae1a1d6908d20b2aa9d6301f9"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"


def main() -> None:
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA or \
            hashlib.sha256(GAMMA.read_bytes()).hexdigest() != GAMMA_SHA:
        raise AssertionError("input drift")
    columns = [{(t, a, b): complex(re, im) for t, a, b, re, im in col}
               for col in json.loads(SOURCE.read_text())["columns"]]
    if len(columns) != 9 or any(len(col) != 224 for col in columns):
        raise AssertionError("source shape")
    flat = struct.unpack_from("<11264h", GAMMA.read_bytes(), 72)
    gamma = [[[flat[1024 * v + 32 * a + b] for b in range(32)] for a in range(32)]
             for v in range(11)]
    real_screen = [gamma[0]]
    for i in range(2, 6):
        real_screen.append([[gamma[i][a][b] + gamma[i + 5][a][b]
                             for b in range(32)] for a in range(32)])
        real_screen.append([[gamma[i][a][b] - gamma[i + 5][a][b]
                             for b in range(32)] for a in range(32)])
    phase = (-1, -1, 1j, -1, 1j, -1, 1j, -1, 1j)
    order = (1, 2, 3, 4, 5, 6, 7, 8, 0)
    screen = [[[phase[i] * value for value in row] for row in real_screen[i]]
              for i in order]
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {value: i for i, value in enumerate(triples)}

    def wedge(out, t, a, b, value):
        if a == b or not value:
            return
        if a > b:
            a, b, value = b, a, -value
        out[t, a, b] += value

    comparisons = 0
    max_abs = 0
    for r, s in itertools.combinations(range(9), 2):
        sigma = [[sum(screen[r][a][k] * screen[s][k][b] for k in range(32))
                  for b in range(16)] for a in range(16)]
        dual = [[-sigma[b][a] for b in range(16)] for a in range(16)]
        for i, column in enumerate(columns):
            out = defaultdict(complex)
            for (t, a, b), value in column.items():
                triple = triples[t]
                for slot, k in enumerate(triple):
                    if k not in (r, s):
                        continue
                    moved = list(triple)
                    moved[slot] = r if k == s else s
                    if len(set(moved)) != 3:
                        continue
                    parity = (-1) ** sum(moved[x] > moved[y] for x in range(3)
                                         for y in range(x + 1, 3))
                    wedge(out, triple_index[tuple(sorted(moved))], a, b,
                          value * parity * (2 if k == s else -2))
                for x in range(16):
                    wedge(out, t, x, b, dual[x][a] * value)
                    wedge(out, t, a, x, dual[x][b] * value)
            out = {key: value for key, value in out.items() if value}
            expected = ({key: (2 if i == s else -2) * value
                         for key, value in columns[r if i == s else s].items()}
                        if i in (r, s) else {})
            if out != expected:
                raise AssertionError(f"Lie covariance {(r, s, i)}")
            comparisons += len(set(out) | set(expected))
            max_abs = max(max_abs, max((abs(x.real) + abs(x.imag)
                                        for x in out.values()), default=0))
    gram = [[sum(value.conjugate() * columns[j].get(key, 0)
                 for key, value in columns[i].items())
             for j in range(9)] for i in range(9)]
    if any(gram[i][j] != (224 if i == j else 0)
           for i in range(9) for j in range(9)):
        raise AssertionError("source Gram")
    if max_abs >= 2 ** 40:
        raise AssertionError("Gaussian integer exactness bound")
    receipt = {
        "schema": "degree14-dual-source-covariance-independent-audit-v1",
        "passed": True,
        "source_sha256": SOURCE_SHA,
        "gamma_sha256": GAMMA_SHA,
        "physical_H_order": [f"H{i}" for i in range(2, 11)],
        "dual_D_action": "-transpose(Gamma_Hr Gamma_Hs)",
        "lie_generator_column_identities": 36 * 9,
        "full_sparse_union_coordinate_comparisons": comparisons,
        "hermitian_gram_diagonal": [224] * 9,
        "hermitian_gram_offdiagonal_zero": True,
        "maximum_transformed_coordinate_abs_sum": int(max_abs),
        "boundary": "Final source vector covariance and rank only; no scalar image or irreducibility conclusion.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
