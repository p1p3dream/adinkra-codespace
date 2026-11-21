#!/usr/bin/env python3
"""Exact momentum-induced septimal residual of scalar-positive theta-six source."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_full_witness as witness
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as quartic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta7_residual.json'
PAYLOAD=BASE/'theta7_residual_sparse.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    with gzip.open(witness.SOURCE_PAYLOAD,'rt') as handle:
        data=json.load(handle)['rows']
    source={(tuple(form),mask):complex(re,im)
            for form,mask,re,im in data}
    if len(source)!=471520:raise AssertionError('source support')
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=sextic.projected_actions(gamma,c,metric,dual_gamma)
    momentum=c@g[1]
    paction=[[(rho,complex(momentum[beta,rho]))
              for rho in range(32) if momentum[beta,rho]] for beta in range(32)]
    out=defaultdict(complex)
    for (form,mask),value in source.items():
        for beta in range(32):
            for rho,pvalue in paction[beta]:
                if mask>>rho&1:continue
                orientation=-1 if (mask&((1<<rho)-1)).bit_count()&1 else 1
                target=mask|(1<<rho)
                for a,alpha,coefficient in actions[form][beta]:
                    out[(a,alpha,target)]+=value*pvalue*orientation*coefficient
    result={key:quartic.gaussian(value) for key,value in out.items() if value}
    selected={key:value for key,value in result.items()
              if sextic.selected(*key)}
    records=[[a,alpha,mask,pair[0],pair[1]]
             for (a,alpha,mask),pair in sorted(result.items())]
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta7-residual-sparse-v1',
                        'rows':records},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta7-residual-v1',
            'passed':True,'source_support':len(source),
            'projected_theta7_support':len(result),
            'selected_theta7_support':len(selected),
            'maximum_absolute_numerator':max((max(abs(x) for x in pair)
                                              for pair in result.values()),default=0),
            'first_nonzero':([*next(iter(result))[0:2],next(iter(result))[2],
                              *next(iter(result.values()))] if result else None),
            'payload':str(PAYLOAD.relative_to(ROOT)),
            'payload_sha256':sha(PAYLOAD),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (witness.OUT,witness.SOURCE_PAYLOAD,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'Exact nonzero-null p-induced theta7 residual of one scalar-positive theta6 symbol source. Its membership in theta8 projected-D image is untested. C_sigma, Fhat and physical head remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':len(result),'selected_support':len(selected),
                      'payload_sha256':sha(PAYLOAD)}))


if __name__=='__main__':main()
