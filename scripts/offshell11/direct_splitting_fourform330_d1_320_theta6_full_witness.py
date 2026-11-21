#!/usr/bin/env python3
"""Full-row P320 symbol verification for a scalar-positive sextic source."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_selected_kernel as kernel
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta6_full_witness.json'
SOURCE_PAYLOAD=BASE/'theta6_full_witness_source.json.gz'
BASIS_INDEX=13


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    vector=json.loads(kernel.OUT.read_text())['basis'][BASIS_INDEX]
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=sextic.projected_actions(gamma,c,metric,dual_gamma)
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    source=defaultdict(complex);index=0;used=[]
    for branch in image.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.transport.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:image.vector_transport(ext,branch) for ext in exts}
        for j,_ in enumerate(receipt['modules'][label]['copy_labels']):
            coefficient=vector[index]
            if coefficient:
                column=image.source_column([row[j] for row in payload[label]],
                                           exts,transformed,spinor)
                for key,value in column.items():source[key]+=coefficient*value
                used.append([index,coefficient,len(column)])
            index+=1
    if index!=105:raise AssertionError('105 source columns')
    source={key:value for key,value in source.items() if value}
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta6-full-witness-source-v1',
                        'rows':[[list(form),mask,*image.gaussian(value)]
                                for (form,mask),value in sorted(source.items())]},
                       separators=(',',':')).encode()
    with SOURCE_PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    out=defaultdict(complex)
    for (form,mask),value in source.items():
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            orientation=-1 if (mask&(bit-1)).bit_count()&1 else 1
            target=mask^bit
            for a,alpha,coefficient in actions[form][beta]:
                out[(a,alpha,target)]+=value*orientation*coefficient
    nonzero={key:value for key,value in out.items() if value}
    if nonzero:raise AssertionError(('full P320 symbol residual',len(nonzero),
                                     next(iter(nonzero.items()))))
    l=json.loads((BASE/f'theta6_l_probe_basis_{BASIS_INDEX}.json').read_text())
    two=json.loads((BASE/'theta6_l_two_coordinate.json').read_text())
    if l['L330_theta4_support']!=120:
        raise AssertionError('L330 full-output support')
    values=two['selected_kernel_L_residuals'][BASIS_INDEX]
    if values!=[[[384384,1],[0,1]],[[384384,1],[0,1]]]:
        raise AssertionError('scalar coordinate canary')
    report={'schema':'direct-splitting-fourform330-320-theta6-full-witness-v1',
            'passed':True,'basis_index':BASIS_INDEX,'source_columns':used,
            'source_support':len(source),'projected_row_keys_visited':len(out),
            'nonzero_projected_rows':len(nonzero),
            'L330_theta4_support':l['L330_theta4_support'],
            'L330_two_scalar_coordinates':values,
            'source_payload':str(SOURCE_PAYLOAD.relative_to(ROOT)),
            'source_payload_sha256':sha(SOURCE_PAYLOAD),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (kernel.OUT,lowering.OUT,lowering.PAYLOAD,
                                     BASE/f'theta6_l_probe_basis_{BASIS_INDEX}.json',
                                     BASE/'theta6_l_two_coordinate.json',
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'One exact sextic Spin9-singlet source has zero complete p=0 P320 symbol and nonzero L330 theta4 image. At fixed nonzero null p, the momentum-induced theta7 residual and its theta8 correction remain open, as do C_sigma, Fhat and physical head.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'source_support':len(source),'visited':len(out),
                      'L_support':l['L330_theta4_support']}))


if __name__=='__main__':main()
