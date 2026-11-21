#!/usr/bin/env python3
"""Quintic residuals for every exact quadratic/quartic first-lift relation."""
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
OUT=BASE/'theta5_affine.json'
PAYLOAD=BASE/'theta5_affine_sparse.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    kernel=json.loads(quartic.OUT.read_text())['exact_kernel_basis']
    if len(kernel)!=6 or sum(bool(v[30] or v[31]) for v in kernel)!=1:
        raise AssertionError('first-lift kernel basis')
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=quartic.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=sextic.projected_actions(gamma,c,metric,dual_gamma)
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    needed={j for vector in kernel for j,value in enumerate(vector[:30]) if value}
    source_columns={};index=0
    for branch in quartic.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:quartic.vector_transport(ext,branch) for ext in exts}
        for j,_ in enumerate(receipt['modules'][label]['copy_labels']):
            if index in needed:
                source_columns[index]=quartic.source_column(
                    [row[j] for row in payload[label]],exts,transformed,spinor)
            index+=1
    if index!=30 or len(source_columns)!=len(needed):raise AssertionError('source columns')
    momentum=c@g[1]
    paction=[[(rho,complex(momentum[beta,rho]))
              for rho in range(32) if momentum[beta,rho]] for beta in range(32)]
    residuals=[];source_support=[];supports=[];selected_support=[]
    for vector in kernel:
        source=defaultdict(complex)
        for j,coefficient in enumerate(vector[:30]):
            if coefficient:
                for key,value in source_columns[j].items():
                    source[key]+=coefficient*value
        source={key:value for key,value in source.items() if value}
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
        residuals.append(result);source_support.append(len(source));supports.append(len(result))
        selected_support.append(sum(sextic.selected(*key) for key in result))
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta5-affine-sparse-v1',
                        'columns':[[[a,alpha,mask,pair[0],pair[1]]
                                    for (a,alpha,mask),pair in sorted(result.items())]
                                   for result in residuals]},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta5-affine-v1',
            'passed':True,'kernel_defect_coefficients':[v[-2:] for v in kernel],
            'theta4_source_support':source_support,
            'projected_theta5_support':supports,'selected_theta5_support':selected_support,
            'payload':str(PAYLOAD.relative_to(ROOT)),'payload_sha256':sha(PAYLOAD),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (quartic.OUT,lowering.OUT,lowering.PAYLOAD,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'All six exact first-lift kernel directions, including five homogeneous quartic lines. Full projected quintic residuals, not yet tested against complete sextic correction image or source constraints.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'source_support':source_support,'theta5_support':supports,
                      'selected_support':selected_support,'payload_sha256':sha(PAYLOAD)}))


if __name__=='__main__':main()
