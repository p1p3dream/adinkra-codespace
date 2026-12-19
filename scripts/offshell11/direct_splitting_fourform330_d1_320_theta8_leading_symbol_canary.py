#!/usr/bin/env python3
"""Compare reverse-action selected symbol with a full physical source evaluation."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as prior
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TRANSPORT=BASE/'theta8_leading_transport_k4_126_0_2.json'
ROWS=BASE/'theta8_leading_selected_rows.json'
FAST=BASE/'theta8_leading_selected_symbol_k4_126_0_2.json.gz'
OUT=BASE/'theta8_leading_symbol_canary.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    transport=json.loads(TRANSPORT.read_text())
    with gzip.open(ROOT/transport['payload'],'rt') as handle:
        payload=json.load(handle)['rows']
    phase=json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    exts=list(itertools.combinations(range(9),lowering.LENGTHS['126']))
    transformed={ext:image.vector_transport(ext,'126') for ext in exts}
    source=image.source_column([row[0] for row in payload],exts,
                               transformed,spinor)
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                     [c@x@(-c) for x in gamma])
    rows=[tuple(row) for row in json.loads(ROWS.read_text())['rows'][:100]]
    direct=prior.image(source,actions,set(rows),{row[2] for row in rows})
    with gzip.open(FAST,'rt') as handle:
        fast=json.load(handle)['columns'][0]['rows']
    lookup={rows[entry[0]]:(entry[1][0],entry[2][0])
            for entry in fast if entry[0]<100}
    if any(entry[1][1]!=1 or entry[2][1]!=1
           for entry in fast if entry[0]<100):
        raise AssertionError('nonintegral fast canary')
    if direct!=lookup:
        raise AssertionError(('direct versus reverse action',len(direct),len(lookup)))
    if not direct:
        raise AssertionError('empty canary')
    mutated=dict(lookup)
    key=next(iter(mutated))
    old=mutated[key]
    mutated[key]=(old[0]+1,old[1])
    if mutated==direct:
        raise AssertionError('mutation not detected')
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-symbol-canary-v1',
        'passed':True,'full_physical_source_support':len(source),
        'target_rows':len(rows),'nonzero_compared_rows':len(direct),
        'all_exact_cells_equal':True,'one_entry_mutation_detected':True,
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (TRANSPORT,ROOT/transport['payload'],ROWS,FAST)},
        'boundary':'Full-source versus reverse-action equality on the first '
                   '100 deterministic central target rows for one source '
                   'column only. Not a complete symbol-rank certificate.',
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'compared_rows':len(direct)}))


if __name__=='__main__':main()
