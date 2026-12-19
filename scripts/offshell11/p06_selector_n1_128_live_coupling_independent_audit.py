#!/usr/bin/env python3
"""Independent sparse modular rank and exact highest checks for two N1 couplings."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import p06_selector_n1_128_live_total768_couplings as producer

BASE = ROOT / 'docs/11d-offshell-work/P06'
INPUT = BASE / 'actual-image-selector-n1-128-live-total768-couplings.json'
OUTPUT = BASE / 'actual-image-selector-n1-128-live-coupling-independent-audit.json'


def rank_sparse(columns, prime):
    pivots = {}
    for column in columns:
        row = {k: v % prime for k, v in column.items() if v % prime}
        while row:
            lead = min(row)
            if lead not in pivots:
                inv = pow(row[lead], -1, prime)
                pivots[lead] = {k: v * inv % prime for k, v in row.items()}
                break
            coeff = row[lead]
            for key, value in pivots[lead].items():
                new = (row.get(key, 0) - coeff * value) % prime
                if new:
                    row[key] = new
                else:
                    row.pop(key, None)
    return len(pivots)


def main():
    receipt = json.loads(INPUT.read_text())
    left = json.loads(producer.LEFT.read_text())
    gamma = producer.spin.read_gamma()
    phases = json.loads(producer.PHASE.read_text())['abstract_spinor_phase_from_physical']
    right = producer.right_bases(gamma, phases)
    out = []
    for item in receipt['entries']:
        highest = tuple(item['left_highest'])
        left_entry = next(e for e in left['entries'] if tuple(e['doubled_highest']) == highest)
        module = producer.left_module({tuple(r[:3]): r[3] for r in left_entry['seed']})
        columns = []
        for weight, states in module.items():
            complement = tuple(producer.TARGET[i] - weight[i] for i in range(4))
            columns.extend(producer.couple(l, r) for l in states for r in right.get(complement, []))
        assert len(columns) == item['coupling_weight_columns']
        rows = defaultdict(dict)
        for column, state in enumerate(columns):
            for root in range(4):
                for key, value in producer.raise_state(state, root).items():
                    rows[(root, key)][column] = value
        matrix_cols = [{row: values.get(i, 0) for row, values in rows.items() if values.get(i, 0)}
                       for i in range(len(columns))]
        ranks = {str(p): rank_sparse(matrix_cols, p) for p in (2147483647, 2147483629)}
        seed = {tuple(r[:5]): r[5] for r in item['highest_seed']}
        assert len(seed) == item['highest_support']
        assert all(not producer.raise_state(seed, root) for root in range(4))
        assert all(value == item['raising_rank'] for value in ranks.values())
        out.append({'left_dimension': item['left_dimension'], 'module_dimension': sum(map(len, module.values())),
                    'weight_columns': len(columns), 'raising_rows': len(rows), 'modular_ranks': ranks,
                    'exact_highest_zero': True, 'highest_support': len(seed)})
    result = {'schema': 'p06-selector-n1-128-live-coupling-independent-audit-v1',
              'passed': True, 'input_sha256': hashlib.sha256(INPUT.read_bytes()).hexdigest(),
              'entries': out, 'scope': 'Independent sparse modular rank at two primes and exact four-root highest checks; uses archived representation action definitions and does not audit physical or unit-Fock adapters.'}
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(hashlib.sha256(OUTPUT.read_bytes()).hexdigest(), out)


if __name__ == '__main__':
    main()
