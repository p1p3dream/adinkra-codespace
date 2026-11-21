#!/usr/bin/env python3
"""Selected theta-seven momentum residuals for all 105 theta-six source columns."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta6_all_kernel_residuals.json'
PAYLOAD=BASE/'theta6_all_kernel_residuals_selected.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def selected_momentum_image(source,actions,predecessors,keys):
    out=defaultdict(complex)
    for (form,mask),value in source.items():
        for beta,pvalue,orientation,target in predecessors.get(mask,()):
            for a,alpha,coefficient in actions[form][beta]:
                key=(a,alpha,target)
                if key in keys:
                    out[key]+=value*pvalue*orientation*coefficient
    return {key:prior.gaussian(value) for key,value in out.items() if value}


def main():
    selected,keys,masks=screen.screen_rows()
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=prior.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    actions=sextic.projected_actions(gamma,c,metric,[c@x@(-c) for x in gamma])
    for rows in actions.values():
        for entries in rows:
            for _,_,value in entries:prior.gaussian(value)
    momentum=c@g[1]
    paction=[[(rho,complex(momentum[beta,rho]))
              for rho in range(32) if momentum[beta,rho]] for beta in range(32)]
    for rows in paction:
        for _,value in rows:prior.gaussian(value)
    predecessors=defaultdict(list)
    for target in masks:
        for beta,rows in enumerate(paction):
            for rho,pvalue in rows:
                bit=1<<rho
                if target&bit:
                    source=target^bit
                    orientation=-1 if (source&(bit-1)).bit_count()&1 else 1
                    predecessors[source].append((beta,pvalue,orientation,target))
    columns=[];labels=[];supports=[]
    for branch in prior.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.transport.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        for j,(degree,copy) in enumerate(receipt['modules'][label]['copy_labels']):
            source=prior.source_column([row[j] for row in payload[label]],
                                       exts,transformed,spinor)
            if any(max(abs(x) for x in prior.gaussian(value))>=2**53
                   for value in source.values()):
                raise AssertionError('source precision')
            column=selected_momentum_image(source,actions,predecessors,keys)
            columns.append(column);labels.append([branch,degree,copy])
            supports.append([len(source),len(column)])
            if len(columns)%10==0:
                print(json.dumps({'processed':len(columns),
                                  'source_support':len(source),
                                  'selected_support':len(column)}),flush=True)
    if len(columns)!=105:raise AssertionError('105 columns')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta6-all-kernel-residual-payload-v1',
                        'columns':[[[a,alpha,mask,*pair]
                                    for (a,alpha,mask),pair in sorted(column.items())]
                                   for column in columns]},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta6-all-kernel-residuals-v1',
            'passed':True,'source_columns':len(columns),
            'selected_rows':len(selected),'selection_stride':screen.STRIDE,
            'column_labels':labels,'source_and_selected_supports':supports,
            'payload':str(PAYLOAD.relative_to(ROOT)),
            'payload_sha256':sha(PAYLOAD),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (lowering.OUT,lowering.PAYLOAD,screen.RESIDUAL,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'Exact Gaussian-integer momentum residuals on the fixed witness selected target row set for all105 theta-six scalar source columns. Kernel combinations and theta-eight quotient rank are separate. No full target or generic-null lift claimed.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'payload_sha256':sha(PAYLOAD),'selected_rows':len(selected),
                      'total_selected_support':sum(s[1] for s in supports)}),flush=True)


if __name__=='__main__':main()
