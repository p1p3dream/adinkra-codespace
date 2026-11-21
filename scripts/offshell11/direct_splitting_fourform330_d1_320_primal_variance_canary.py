#!/usr/bin/env python3
"""Direct Spin9 Lie canaries for corrected theta source transport."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as four
import direct_splitting_fourform330_d1_320_theta6_lowering as six
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/primal_variance_canary.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def lie_residual(source,h,i,j):
    spin=h[i]@h[j]/2
    action=[[(alpha,complex(spin[alpha,beta]))
             for alpha in range(32) if spin[alpha,beta]] for beta in range(32)]
    out=defaultdict(complex)
    for (ext,mask),value in source.items():
        for slot,axis in enumerate(ext):
            moved=(2+j if axis==2+i else 2+i if axis==2+j else None)
            if moved is None:continue
            changed=ext[:slot]+(moved,)+ext[slot+1:]
            orientation=image.sign(changed)
            if orientation:
                # External coefficients carry the contragredient action.
                out[(tuple(sorted(changed)),mask)]-=value*orientation*(
                    -1 if axis==2+i else 1)
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            lower=-1 if (mask&(bit-1)).bit_count()&1 else 1
            old=mask^bit
            for alpha,coefficient in action[beta]:
                if old>>alpha&1:continue
                labels=[x for x in range(32) if old>>x&1]+[alpha]
                orientation=image.sign(labels)
                out[(ext,old|(1<<alpha))]+=value*coefficient*lower*orientation
    return sum(value!=0 for value in out.values())


def target_lie_residual(target,h,i,j,wrong_alpha=False):
    spin=h[i]@h[j]/2
    alpha_action=spin if wrong_alpha else -spin.T
    theta=[[(a,complex(spin[a,b])) for a in range(32) if spin[a,b]]
           for b in range(32)]
    alpha=[[(a,complex(alpha_action[a,b])) for a in range(32)
            if alpha_action[a,b]] for b in range(32)]
    out=defaultdict(complex)
    for (vector,beta,triple),pair in target.items():
        value=complex(*pair)
        mask=sum(1<<index for index in triple)
        moved=(2+j if vector==2+i else 2+i if vector==2+j else None)
        if moved is not None:
            out[(moved,beta,mask)]+=value*(-1 if vector==2+i else 1)
        for a,coefficient in alpha[beta]:
            out[(vector,a,mask)]+=value*coefficient
        for old in triple:
            bit=1<<old;remaining=mask^bit
            lower=-1 if (mask&(bit-1)).bit_count()&1 else 1
            for a,coefficient in theta[old]:
                if remaining>>a&1:continue
                labels=[x for x in range(32) if remaining>>x&1]+[a]
                out[(vector,beta,remaining|(1<<a))]+=(
                    value*coefficient*lower*image.sign(labels))
    return sum(value!=0 for value in out.values())


def main():
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    primal=image.spinor_maps(g,c,phase,cd.charge_dual())
    # Obsolete dual map, retained solely as a mutation control.
    old=[]
    for offset in (0,16):
        old.append([])
        for i,(j,value) in enumerate(cd.charge_dual()[:16]):
            old[-1].append((offset+j,(value*phase[i],0)))
    # The active half uses the null-leg bridge rather than a copied label.
    bridge=g[6][16:,:16]
    old[1]=[]
    for i,(j,value) in enumerate(cd.charge_dual()[:16]):
        nz=[(16+k,image.gaussian(bridge[k,j]*value*phase[i]))
            for k in range(16) if bridge[k,j]]
        if len(nz)!=1:raise AssertionError('old active map')
        old[1].append(nz[0])
    sources={};mutations={};target_control={}
    for degree,lowering in ((4,four),(6,six)):
        with gzip.open(lowering.PAYLOAD,'rt') as handle:
            payload=json.load(handle)['modules']
        ext=list(itertools.combinations(range(9),2))
        transformed={e:image.vector_transport(e,'36') for e in ext}
        records=[row[0] for row in payload['36']]
        source=image.source_column(records,ext,transformed,primal)
        mutant=image.source_column(records,ext,transformed,old)
        checks={f'{i},{j}':lie_residual(source,h,i,j)
                for i,j in itertools.combinations(range(9),2)}
        if any(checks.values()):raise AssertionError((degree,checks))
        sources[str(degree)]={'support':len(source),'lie_generators':len(checks),
                              'nonzero_lie_residuals':sum(checks.values())}
        mutations[str(degree)]={'H0,H1':lie_residual(mutant,h,0,1),
                                'H0,H8':lie_residual(mutant,h,0,8)}
        if not any(mutations[str(degree)].values()):
            raise AssertionError('dual-spinor mutation missed')
        if degree==4:
            gamma=[g[1]+g[6],g[1]-g[6]]+h
            metric=[1,-1]+[1]*9
            dual_gamma=[c@x@(-c) for x in gamma]
            actions={}
            for form in itertools.combinations(range(11),4):
                _,raw=jet.matrices(gamma,c,metric,form)
                actions[form]=[[(a,alpha,complex(raw[a][alpha,beta]))
                                for a in range(11) for alpha in range(32)
                                if raw[a][alpha,beta]] for beta in range(32)]
            target=image.projected_derivative(source,actions,dual_gamma,metric)
            residuals={f'{i},{j}':target_lie_residual(target,h,i,j)
                       for i,j in itertools.combinations(range(9),2)}
            if any(residuals.values()):raise AssertionError('target Lie commutator')
            target_control={'source_support':len(source),'image_support':len(target),
                            'lie_generators':len(residuals),
                            'nonzero_lie_residuals':sum(residuals.values()),
                            'wrong_alpha_H0_H1':target_lie_residual(target,h,0,1,True)}
            if not target_control['wrong_alpha_H0_H1']:
                raise AssertionError('target alpha mutation missed')
    report={'schema':'direct-splitting-fourform330-320-primal-variance-canary-v1',
            'passed':True,'sources':sources,'old_dual_mutation':mutations,
            'target_operator_equivariance':target_control,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (four.OUT,four.PAYLOAD,six.OUT,six.PAYLOAD,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'One representative external36 source at theta4 and theta6 under all36 Cartesian Spin9 Lie generators, plus all36 target Lie commutators on its corrected P320 image. Wrong primal target-alpha mutation detected. Full30/105 source and map equivariance remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'sources':sources,'mutations':mutations}))


if __name__=='__main__':main()
