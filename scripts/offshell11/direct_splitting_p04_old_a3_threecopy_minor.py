#!/usr/bin/env python3
"""Portable exact pivot minor and mutation check for the old-A3 three-copy commutant."""
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_threecopy_commutant_v1.json'
OUT = ROOT / 'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_threecopy_minor_v1.json'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def determinant(matrix):
    a = [[Q(x) for x in row] for row in matrix]
    n = len(a)
    sign = Q(1)
    for c in range(n):
        k = next((r for r in range(c, n) if a[r][c]), None)
        assert k is not None
        if k != c:
            a[k], a[c] = a[c], a[k]
            sign = -sign
        z = a[c][c]
        sign *= z
        for r in range(c+1, n):
            if a[r][c]:
                q = a[r][c]/z
                for j in range(c+1, n):
                    a[r][j] -= q*a[c][j]
                a[r][c] = 0
    return sign


def main():
    source = json.loads(SOURCE.read_text())
    rows = [x['row'] for x in source['X_pivot_rows']+source['new_Y_pivot_rows']]
    assert len(rows) == 10 and all(len(row) == 11 for row in rows)
    ident = [Q(1),Q(1),Q(1),Q(0),Q(0),Q(0),Q(1),Q(0),Q(0),Q(0),Q(1)]
    assert all(sum(Q(x)*y for x,y in zip(row,ident)) == 0 for row in rows)
    det = determinant([[Q(z) for z in row[:10]] for row in rows])
    assert det != 0
    mutated = [Q(z) for z in rows[-1]]
    mutated[0] += 1
    assert sum(x*y for x,y in zip(mutated,ident)) == 1
    result = {'schema':'direct-splitting-p04-old-a3-threecopy-minor-v1', 'passed':True,
      'source_sha256':sha(SOURCE), 'script_sha256':sha(Path(__file__)),
      'row_count':10, 'deleted_identity_column':10, 'determinant':str(det),
      'identity_kernel':[str(z) for z in ident], 'identity_residuals':[0]*10,
      'one_row_mutation':{'row_index':9,'column_index':0,'delta':1,'identity_response':1},
      'boundary':'Compact exact rank10 lower bound and identity upper bound on the saved 11-variable X/Y row system; full raw X/Y generation is bound separately.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'determinant':str(det)}))


if __name__=='__main__': main()
