#!/usr/bin/env python3
"""Leading L330 action on exact selected-kernel sextic combinations."""
import argparse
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
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('basis_index',type=int,nargs='?')
    parser.add_argument('--column',type=int)
    args=parser.parse_args()
    if (args.basis_index is None)==(args.column is None):
        raise AssertionError('choose one basis or one column')
    vectors=json.loads(kernel.OUT.read_text())['basis']
    vector=(vectors[args.basis_index] if args.basis_index is not None else
            [int(j==args.column) for j in range(105)])
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    forms={ext:jet.matrices(gamma,c,metric,ext)[0]
           for ext in itertools.combinations(range(11),4)}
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
    if index!=105:raise AssertionError('105 source channels')
    source={key:value for key,value in source.items() if value}
    out=defaultdict(complex)
    for (form,mask),value in source.items():
        labels=[i for i in range(32) if mask>>i&1]
        b=forms[form]
        for r in range(6):
            for s in range(r+1,6):
                coefficient=b[labels[r],labels[s]]
                if coefficient:
                    reduced=mask^(1<<labels[r])^(1<<labels[s])
                    out[reduced]+=value*coefficient*(-1 if (r+s-1)&1 else 1)
    result={mask:image.gaussian(value) for mask,value in out.items() if value}
    label=(f'basis_{args.basis_index}' if args.basis_index is not None else
           f'column_{args.column}')
    path=BASE/f'theta6_l_probe_{label}.json'
    payload=path.with_suffix('.sparse.json.gz')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta6-L-sparse-v1',
                        'rows':[[mask,pair[0],pair[1]]
                                for mask,pair in sorted(result.items())]},
                       separators=(',',':')).encode()
    with payload.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta6-L-probe-v1',
            'passed':True,'selected_kernel_basis_index':args.basis_index,
            'source_column_index':args.column,
            'source_columns':used,'source_support':len(source),
            'L330_theta4_support':len(result),
            'first_nonzero':([next(iter(result.items()))[0],
                              next(iter(result.items()))[1]] if result else None),
            'max_abs_L330_coefficient':max((max(abs(x) for x in pair)
                                            for pair in result.values()),default=0),
            'payload':str(payload.relative_to(ROOT)),
            'payload_sha256':sha(payload),
            'bindings':{str(x.relative_to(ROOT)):sha(x)
                        for x in (kernel.OUT,lowering.OUT,lowering.PAYLOAD,
                                  cd.GAMMA,cd.SCREEN)},
            'boundary':'This L330 action is on one exact selected-row P320 kernel vector. Full projected-D target rows must vanish before it is a valid source solution.'}
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),'sha256':sha(path),
                      'source_support':len(source),'L_support':len(result),
                      'used':used}))


if __name__=='__main__':main()
