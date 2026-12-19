#!/usr/bin/env python3
"""Vector theta8 channels that can touch the exact s1 old-only obstruction rows."""
import hashlib, json, sys
from collections import Counter
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_jet_witness as jet

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
REL = BASE/'coupled_vector_320_transverse_third_s1_exact_row_obstruction_v1.json'
CHAR = BASE/'coupled_vector_320_theta8_character_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_vector_support_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    relation = json.loads(REL.read_text())
    character = json.loads(CHAR.read_text())
    assert relation['passed'] and character['passed']
    g,c,h = scalar.frame()
    gamma = [g[1]+g[6],g[1]-g[6]]+h
    metric = [1,-1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    actions = {}
    for ext in range(11):
        raw = [np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected,_ = jet.project(raw,dual,metric)
        actions[ext] = {(a,alpha,beta)
                        for a in range(11) for alpha in range(32)
                        for beta in range(32) if projected[a][alpha,beta]}
    hits = Counter()
    for item in relation['primitive_integer_row_relation_terms']:
        a,alpha,mask,component = item['target']
        grade = (mask&65535).bit_count()
        for ext, action in actions.items():
            label = 'scalar' if ext<2 else 'vector9'
            for beta in range(32):
                if mask>>beta&1: continue
                source_grade = grade+(beta<16)
                if source_grade not in (1,2,3,4,5): continue
                if (a,alpha,beta) in action:
                    hits[source_grade,label] += 1
    bygrade = []
    eligible = 0
    for k in (1,2,3,4,5):
        row = character['theta8_by_radical_degree'][k]
        labels = [label for label in ('scalar','vector9') if hits[k,label]]
        count = sum(row['scalar_copies']*2 if label=='scalar'
                    else row['vector9_copies'] for label in labels)
        eligible += count
        bygrade.append({'radical_degree':k,'possible_external_types':labels,
                        'action_coordinate_hits':{label:hits[k,label]
                                                  for label in ('scalar','vector9')},
                        'operator_eligible_physical_channels':count})
    assert eligible > 0
    report = {
        'schema':'direct-splitting-coupled-vector-320-transverse-third-s1-vector-support-v1',
        'passed':True, 'exact_old_obstruction_rows':len(relation['primitive_integer_row_relation_terms']),
        'by_radical_degree':bygrade,
        'operator_eligible_vector_theta8_channels':eligible,
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (REL,CHAR,Path(jet.__file__),Path(__file__))},
        'boundary':'Action support on the 67 exact old-only obstruction rows. Positive support does not mean the row covector responds to any vector highest channel. Highest bases, transport, actual row responses and a coupled-parent conclusion remain open.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'eligible':eligible,'bygrade':bygrade}))

if __name__=='__main__':
    main()
