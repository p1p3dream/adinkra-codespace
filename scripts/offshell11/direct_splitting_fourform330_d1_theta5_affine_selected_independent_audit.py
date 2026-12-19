#!/usr/bin/env python3
"""Independent selected quintic momentum-wedge and W320 projection replay."""
from __future__ import annotations
import gzip,hashlib,itertools,json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np
import direct_splitting_fourform330_d1_320_theta4_independent_audit as old
from direct_splitting_fourform330_d1_320_theta4_full_relation_independent_audit import J_SIGNS
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIMARY=BASE/'theta5_affine.json';PAYLOAD=BASE/'theta5_affine_sparse.json.gz'
KERNEL=BASE/'theta4_image.json';LOWERING=BASE/'theta4_lowering.json'
SOURCE=BASE/'theta4_intertwiners.json.gz';PARTICULAR=BASE/'theta5_residual_sparse.json.gz'
OUT=BASE/'theta5_affine_selected_independent_audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    primary=json.loads(PRIMARY.read_text());kernel=json.loads(KERNEL.read_text())['exact_kernel_basis']
    lower=json.loads(LOWERING.read_text())
    with gzip.open(SOURCE,'rt') as f:source_records=json.load(f)['modules']
    with gzip.open(PAYLOAD,'rt') as f:saved=json.load(f)['columns']
    with gzip.open(PARTICULAR,'rt') as f:particular=json.load(f)['rows']
    assert primary['passed'] and len(kernel)==len(saved)==6 and saved[-1]==particular
    g,c,gamma,eta,dual=old.frame()
    transport=old.spinor_transport(g,c)
    spinor=[[(transport[f][15-i][0],transport[f][15-i][1]*J_SIGNS[15-i]) for i in range(16)] for f in range(2)]
    needed={j for v in kernel for j,x in enumerate(v[:30]) if x}
    source_columns={};index=0
    for branch in ('36','84p','84n','126'):
        label='84' if branch.startswith('84') else branch
        degree={'36':2,'84':3,'126':4}[label]
        exts=list(itertools.combinations(range(9),degree))
        pairing=old.coeval(degree)
        physical={ext:old.ext_physical(ext,branch) for ext in exts}
        for copy in range(lower['modules'][label]['multiplicity'] if 'multiplicity' in lower['modules'][label] else len(lower['modules'][label]['copy_labels'])):
            if index in needed:
                records=[row[copy] for row in source_records[label]]
                source_columns[index]=old.make_source(records,exts,pairing,physical,spinor)
            index+=1
    assert index==30 and len(source_columns)==len(needed)
    momentum=c@g[1]
    @lru_cache(None)
    def action(form,a,alpha,beta):
        raw=old.u_matrices(gamma,c,eta)[form]
        trace=sum((eta[j]*dual[j]@raw[j] for j in range(11)),np.zeros((32,32),dtype=complex))
        return complex((11*raw[a]-dual[a]@trace)[alpha,beta])
    summaries=[]
    for column,v in enumerate(kernel):
        source=defaultdict(complex)
        for j,scale in enumerate(v[:30]):
            if scale:
                for key,value in source_columns[j].items():source[key]+=scale*value
        source={k:z for k,z in source.items() if z}
        assert len(source)==primary['theta4_source_support'][column]
        records=saved[column]
        assert len(records)==primary['projected_theta5_support'][column]
        positions=sorted({0,len(records)//3,len(records)//2,2*len(records)//3,len(records)-1})
        replay=[];sign_mutation_detected=False
        by_mask=defaultdict(list)
        for (form,mask),coefficient in source.items():by_mask[mask].append((form,coefficient))
        for pos in positions:
            a,alpha,mask,real,imag=records[pos]
            value=0j;wrong=0j
            for rho in range(32):
                if not mask>>rho&1:continue
                oldmask=mask^(1<<rho)
                sign=-1 if (oldmask&((1<<rho)-1)).bit_count()&1 else 1
                for form,coefficient in by_mask.get(oldmask,()):
                    for beta in range(32):
                        p=momentum[beta,rho]
                        if not p:continue
                        piece=coefficient*complex(p)*action(form,a,alpha,beta)
                        value+=sign*piece;wrong+=piece
            expected=complex(real,imag)
            assert value==expected,(column,pos,value,expected)
            sign_mutation_detected|=wrong!=value
            replay.append({'target':[a,alpha,mask],'coefficient':[real,imag]})
        assert sign_mutation_detected
        summaries.append({'column':column,'source_support':len(source),'theta5_support':len(records),
                          'selected_replayed_rows':replay,'wrong_no_wedge_sign_detected':True})
        print(column,len(source),len(records),flush=True)
    report={'schema':'direct-splitting-fourform330-theta5-affine-selected-independent-audit-v1','passed':True,
            'columns':summaries,'particular_last_column_cellwise_equal':True,
            'scope':'Independent corrected quartic source assembly and exact selected quintic momentum left-wedge/W320 projection cells on all six first-lift kernel directions. Full quintic residual membership in complete sextic image, higher theta, C_sigma and Fhat are separate.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,PAYLOAD,KERNEL,LOWERING,SOURCE,PARTICULAR,old.GAMMA,old.SCREEN)}}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
