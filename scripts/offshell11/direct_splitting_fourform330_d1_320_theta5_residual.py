#!/usr/bin/env python3
"""Exact quintic defect of the surviving quadratic plus quartic lift."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as quartic
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta5_residual.json'
PAYLOAD=BASE/'theta5_residual_sparse.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old=json.loads(quartic.OUT.read_text())
    lifts=[v for v in old['exact_kernel_basis'] if v[30] or v[31]]
    if len(lifts)!=1:raise AssertionError('unique defect line')
    vector=lifts[0]
    if vector[-2:]!=[-720,240]:raise AssertionError('theta2 normalization drift')
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=quartic.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=sextic.projected_actions(gamma,c,metric,dual_gamma)
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    source=defaultdict(complex);index=0;selected=[]
    for branch in quartic.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:quartic.vector_transport(ext,branch) for ext in exts}
        for j,_ in enumerate(receipt['modules'][label]['copy_labels']):
            coefficient=vector[index]
            if coefficient:
                records=[row[j] for row in payload[label]]
                column=quartic.source_column(records,exts,transformed,spinor)
                for key,value in column.items():source[key]+=coefficient*value
                selected.append([index,coefficient,len(column)])
            index+=1
    if index!=30 or [x[0] for x in selected]!=[0,1,15,21]:
        raise AssertionError('quartic correction indices')
    source={key:value for key,value in source.items() if value}
    momentum=c@g[1]
    paction=[[(rho,complex(momentum[beta,rho]))
              for rho in range(32) if momentum[beta,rho]] for beta in range(32)]
    out=defaultdict(complex)
    for (ext,mask),value in source.items():
        for beta in range(32):
            for rho,pvalue in paction[beta]:
                if mask>>rho&1:continue
                orientation=-1 if (mask&((1<<rho)-1)).bit_count()&1 else 1
                quintic=mask|(1<<rho)
                for a,alpha,coefficient in actions[ext][beta]:
                    out[(a,alpha,quintic)]+=value*pvalue*orientation*coefficient
    result={key:quartic.gaussian(value) for key,value in out.items() if value}
    if not result:raise AssertionError('zero quintic defect')
    records=[[a,alpha,mask,pair[0],pair[1]]
             for (a,alpha,mask),pair in sorted(result.items())]
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta5-residual-sparse-v1',
                        'rows':records},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta5-residual-v1',
            'passed':True,'theta2_coefficients':vector[-2:],
            'theta4_selected_columns':selected,'theta4_source_support':len(source),
            'projected_theta5_support':len(result),
            'maximum_absolute_numerator':max(max(abs(x) for x in pair)
                                            for pair in result.values()),
            'payload':str(PAYLOAD.relative_to(ROOT)),'payload_sha256':sha(PAYLOAD),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (quartic.OUT,lowering.OUT,lowering.PAYLOAD,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'First remaining degree-five residual of the exact quadratic/quartic low-grade lift. Not a full solution or a no-go. Membership in the complete 105-channel sextic correction image is next.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'theta4_source_support':len(source),'theta5_support':len(result),
                      'payload_sha256':sha(PAYLOAD)}))


if __name__=='__main__':main()
