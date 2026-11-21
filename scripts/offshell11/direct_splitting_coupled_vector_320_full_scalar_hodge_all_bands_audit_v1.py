#!/usr/bin/env python3
"""Compare every complementary scalar band under exact radical Hodge duality."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_full_scalar_hodge_upper_audit_v1 as base

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
INDEX=BASE/'coupled_vector_320_full_scalar_band_index_v1.json'
HODGE=BASE/'coupled_vector_320_radical_hodge_band_duality_v1.json'
FULL=BASE/'coupled_vector_320_normalized_scalar_full_v1.json'
OUT=BASE/'coupled_vector_320_full_scalar_hodge_all_bands_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    index=json.loads(INDEX.read_text())['by_radical_degree']
    hodge=json.loads(HODGE.read_text())
    full=json.loads(FULL.read_text())
    assert hodge['passed'] and full['passed']
    assert len(hodge['highest_line_checks'])==78
    entries=full['entries']

    def block(kind,k):
        target=k+(1 if kind=='wedge' else -1)
        source_start=index[k]['source_column_start']
        target_start=index[target]['target_row_start']
        rows=index[target]['target_rows']
        cols=index[k]['source_columns']
        values={}
        for row,col,degree,rn,rd,inn,ind in entries:
            if (source_start<=col<source_start+cols and
                target_start<=row<target_start+rows and
                degree==int(kind=='contraction')):
                assert inn==0
                if rn:values[row-target_start,col-source_start]=Fraction(rn,rd)
        return rows,cols,values

    checks=[]
    mutation_detected=False
    for kind,degrees in (('wedge',range(9)),('contraction',range(1,9))):
        for k in degrees:
            high_kind='contraction' if kind=='wedge' else 'wedge'
            high_source=16-k
            sign=(-1)**(k+1 if kind=='wedge' else k)
            rows,cols,low=block(kind,k)
            high_rows,high_cols,high=block(high_kind,high_source)
            assert (rows,cols)==(high_rows,high_cols)
            transported={key:sign*value for key,value in low.items()}
            assert set(transported)==set(high)
            equivalent,components=base.diagonal_equivalence(transported,high)
            assert equivalent
            low_rank=base.rank_mod(transported,rows,cols)
            high_rank=base.rank_mod(high,rows,cols)
            assert low_rank==high_rank
            if not mutation_detected:
                for key in high:
                    changed=dict(high)
                    changed[key]+=1
                    if not base.diagonal_equivalence(transported,changed)[0]:
                        mutation_detected=True
                        break
            checks.append({'low_kind':kind,'low_source_degree':k,
                           'high_kind':high_kind,'high_source_degree':high_source,
                           'shape':[rows,cols],
                           'matched_nonzero_entries':len(low),
                           'modular_rank':low_rank,
                           'diagonal_equivalence_components':components})
    assert len(checks)==17 and mutation_detected
    report={
        'schema':'coupled-vector-320-full-scalar-hodge-all-bands-audit-v1',
        'passed':True,
        'complementary_band_pairs_checked':len(checks),
        'matched_nonzero_entries':sum(x['matched_nonzero_entries'] for x in checks),
        'all_supports_equal':True,
        'all_exact_diagonal_equivalences':True,
        'all_modular_ranks_equal':True,
        'one_entry_mutation_detected':True,
        'checks':checks,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                        for p in (INDEX,HODGE,FULL,Path(base.__file__),Path(__file__))},
        'boundary':'Exact Hodge consistency across all 17 complementary pairs of scalar offdiagonal bands, including the middle pair. This is a cross-check of the specified matrix, not a new independent full construction or unrestricted irreducibility theorem.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'pairs':len(checks),
                      'matched_entries':report['matched_nonzero_entries']}))


if __name__=='__main__':
    main()
