#!/usr/bin/env python3
"""Collect only the literal highest-weight evidence that can add flat grade-23 matter."""

import argparse
from collections import Counter
import json
from pathlib import Path
from shutil import copyfile

from check_frozen_g27_cartan_rank_dimensions import actual_fock, orbit, prodchar
from frozen_spin9_extremal import hw_mults
from seal_frozen_literal_highest import inventory, target_chars
from verify_descendant_prolongation_certificate import sha


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('results', type=Path)
    a.add_argument('out', type=Path)
    a.add_argument('staged', type=Path, nargs='+', help='Each directory contains gpu.json and the original inputs.')
    z = a.parse_args()
    d = z.results/'physical-dual-typed-first-local-gauge-20261119'
    clock = z.results/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json'
    f = Counter(actual_fock(json.loads(clock.read_text())).values())
    T,C = target_chars(12,f)
    A = json.loads((d/'frozen-flat-A3-null-cartan-exact.json').read_text())
    delta = next(b for b in A['degrees'] if b['exterior_degree'] == 12)
    assert delta['rank_exact']
    image = Counter({w:b['ranks'][0] for b in delta['dominant_blocks'] for w in orbit(b['Cartan_weight_doubled'])})
    flat = prodchar(C-image,f)
    active = hw_mults(flat)
    cap = hw_mults(T)
    assert flat.total() == 4004*256 and len(active) == 26
    best, runs, common = {}, {}, None
    for folder in z.staged:
        report = folder/'gpu.json'
        item = json.loads(report.read_text())
        assert item['source_grade'] == 23 and item['prime'] == 257
        if common is None:
            common = item['inputs']
        assert item['inputs'] == common
        runs[str(folder)] = sha(report)
        for b in item['blocks']:
            w = tuple(b['doubled_highest_weight'])
            if w in active and b['joint_rank_lower_bound'] == cap[w]:
                best.setdefault(w,(b,folder))
    assert set(best) == set(active), set(active)-set(best)
    z.out.mkdir(parents=True,exist_ok=False)
    for w,(b,folder) in best.items():
        name = 'w-'+'_'.join(map(str,w))
        (z.out/name).mkdir()
        for key in ('input','plan'):
            x = folder/name/f'{key}.bin'
            y = z.out/name/f'{key}.bin'
            assert sha(x) == b[f'{key}_sha256']
            try:
                y.hardlink_to(x)
            except OSError:
                copyfile(x,y)
    out = z.out/'flat-support-gpu.json'
    out.write_text(json.dumps(dict(schema='11d-frozen-grade23-literal-flat-support-proof-v1',
                                   source_grade=23,prime=257,inputs=common,report_sha256=runs,
                                   blocks=[best[w][0] for w in sorted(best)]),indent=2)+'\n')
    X = inventory(z.results,23,[out],True,z.out)
    assert X['saturated_highest_weights'] == len(active)
    (z.out/'sealed.json').write_text(json.dumps(X,indent=2,sort_keys=True)+'\n')
    print(len(active),X['reachable_flat_matter_rank_lower_bound_regular_PBW'])


if __name__ == '__main__':
    main()
