#!/usr/bin/env python3
"""Choose deterministic exact coordinate rows for the central theta-eight symbol gate."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta8_leading_selected_rows.json'
TRANSPORT = BASE / 'theta8_leading_transport_k4_126_0_2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def score(row):
    a, alpha, mask = row
    raw = f'{a},{alpha},{mask}'.encode()
    return hashlib.blake2b(raw,digest_size=8).digest()


def main():
    receipt = json.loads(TRANSPORT.read_text())
    if not receipt['passed'] or receipt['k'] != 4 or receipt['label'] != '126':
        raise AssertionError('pilot transport')
    payload_path = ROOT / receipt['payload']
    if sha(payload_path) != receipt['payload_sha256']:
        raise AssertionError('pilot payload hash')
    with gzip.open(payload_path,'rt') as handle:
        payload=json.load(handle)['rows']
    phase = json.loads(ROOT.joinpath(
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
    candidates=set()
    sampled=0
    for (form,mask),value in source.items():
        if not value:
            continue
        # Sampling is deterministic, not a completeness assertion.
        if ((form[0]*1315423911+form[-1]*2246822519+mask*2654435761)
                %997):
            continue
        sampled+=1
        for beta in bits(mask):
            target=mask^(1<<beta)
            if (target&65535).bit_count() not in (3,4):
                continue
            for a,alpha,coefficient in actions[form][beta]:
                if coefficient:
                    candidates.add((a,alpha,target))
    rows=sorted(candidates,key=lambda row:(score(row),row))[:4000]
    if len(rows)!=4000:
        raise AssertionError(('insufficient pilot rows',len(rows)))
    grades={str(k):sum((mask&65535).bit_count()==k for _,_,mask in rows)
            for k in (3,4)}
    if not all(grades.values()):
        raise AssertionError('central grade coverage')
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-selected-rows-v1',
        'passed':True,'pilot_source_support':len(source),
        'sampled_pilot_source_terms':sampled,
        'candidate_target_rows':len(candidates),
        'selected_target_rows':len(rows),
        'target_radical_degrees':grades,
        'rows':[list(row) for row in rows],
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (TRANSPORT,payload_path)},
        'boundary':'Deterministic pilot-supported central target coordinate sample '
                   'only. Rank on these rows is a necessary test; a survivor '
                   'requires full symbol verification and outer radical blocks.',
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'pilot_source_support':len(source),
                      'candidates':len(candidates),'rows':len(rows),
                      'grades':grades}),flush=True)


if __name__=='__main__':main()
