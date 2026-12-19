#!/usr/bin/env python3
"""Test an h7 N0-null circuit against the selected source rowspace."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank
ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P06'
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--circuit', type=int, choices=range(1,8), required=True)
    args = parser.parse_args()
    out = BASE / f'actual-image-curvature-fourform-grade8-h7-circuit{args.circuit}-source-rank-preflight-v1.json'
    assert not out.exists()
    paths = []
    def load(name):
        path = BASE / name; paths.append(path)
        data = json.loads(path.read_text()); assert data['passed']
        return data
    def vector(name):
        data = load(name); assert data['source_channels_checked'] == 47
        row = [Fraction(0)] * 47
        for index, value in data['nonzero_source_values']: row[index] = Fraction(value)
        return row
    rank = load('actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json')
    h1 = [vector('actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json')]
    h3 = [vector(f'actual-image-curvature-fourform-grade8-h3-row0-{x}-full47-'+('dual' if x==296 else 'linear-dual')+'-probe-v1.json') for x in (296,872,920,10646,38507)]
    h3 += [vector(f'actual-image-curvature-fourform-grade8-h3-circuit{i}-full47-linear-dual-probe-v1.json') for i in range(1,4)]
    h5 = [vector(f'actual-image-curvature-fourform-grade8-h5-row0-{x}-full47-'+('dual' if x==296 else 'linear-dual')+'-probe-v1.json') for x in (296,872,10646,386,32771)]
    h5 += [vector(f'actual-image-curvature-fourform-grade8-h5-circuit{i}-full47-linear-dual-probe-v1.json') for i in range(1,8)]
    literals = [vector(f'actual-image-curvature-fourform-grade8-h7-row0-{x}-full47-dual-probe-h7-v1.json') for x in (296,872,10646,386,32771,920,38507)]
    circuit = vector(f'actual-image-curvature-fourform-grade8-h7-circuit{args.circuit}-full47-linear-dual-probe-h7-v1.json')
    branch_ranks = {}
    for branch in ('plus','minus'):
        C = [item['row'] for item in rank['branches'][branch]['C_witnesses']]
        base = C + h1 + h3 + h5
        branch_ranks[branch] = [exact_rank(base), exact_rank(base+literals), exact_rank(base+literals+[circuit])]
    result = {'schema':'p06-grade8-h7-circuit-source-rank-preflight-v1','passed':True,
              'circuit_index':args.circuit,'ranks_by_branch':branch_ranks,
              'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (*paths,Path(__file__))},
              'scope':'Source-side rank preflight only. N6 ambient correction and selector admissibility are not tested for this circuit.'}
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(out),branch_ranks)
if __name__ == '__main__': main()
