#!/usr/bin/env python3
"""Exact two-coordinate L330 contraction on all 105 sextic singlets."""
import gzip
import hashlib
import itertools
import json
import sys
from fractions import Fraction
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
OUT=BASE/'theta6_l_two_coordinate.json'
TARGETS=(417792,245760)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    b={form:jet.matrices(gamma,c,metric,form)[0]
       for form in itertools.combinations(range(11),4)}
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    columns=[];labels=[];candidate_records=0
    for branch in image.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.transport.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        ext_index={form:i for i,form in enumerate(exts)}
        transformed={form:image.vector_transport(form,branch) for form in exts}
        for j,(degree,copy) in enumerate(receipt['modules'][label]['copy_labels']):
            values=[[Fraction(0),Fraction(0)] for _ in TARGETS]
            for ext in exts:
                paired,scale=image.inverse_form_metric(ext)
                records=payload[label][ext_index[paired]][j]
                forms=transformed[ext]
                for radical,active,numerator,denominator in records:
                    mapped=[spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
                    labels_mapped=tuple(i for i,_ in mapped)
                    orientation=image.sign(labels_mapped)
                    if not orientation:raise AssertionError('collided spinor labels')
                    mask=sum(1<<i for i in labels_mapped)
                    matches=[k for k,target in enumerate(TARGETS)
                             if mask&target==target]
                    if not matches:continue
                    candidate_records+=1
                    spinor_factor=complex(orientation)
                    for _,pair in mapped:spinor_factor*=complex(*pair)
                    coefficient=Fraction(scale*numerator,denominator)
                    for k in matches:
                        target=TARGETS[k]
                        extra=mask^target
                        if extra.bit_count()!=2:raise AssertionError('quartic target')
                        first=(extra&-extra).bit_length()-1
                        second=(extra^(1<<first)).bit_length()-1
                        pos1=(mask&((1<<first)-1)).bit_count()
                        pos2=(mask&((1<<second)-1)).bit_count()
                        derivative_sign=-1 if (pos1+pos2-1)&1 else 1
                        for physical_form,form_value in forms.items():
                            factor=spinor_factor*form_value*b[physical_form][first,second]
                            if not factor:continue
                            real,imag=image.gaussian(factor)
                            values[k][0]+=coefficient*derivative_sign*real
                            values[k][1]+=coefficient*derivative_sign*imag
            columns.append([[[value.numerator,value.denominator] for value in pair]
                            for pair in values])
            labels.append([branch,degree,copy])
    if len(columns)!=105:raise AssertionError('source count')
    for index in (29,90):
        path=BASE/f'theta6_l_probe_column_{index}.sparse.json.gz'
        with gzip.open(path,'rt') as handle:
            direct={mask:(re,im) for mask,re,im in json.load(handle)['rows']}
        for k,target in enumerate(TARGETS):
            value=columns[index][k]
            if value[0][1]!=1 or value[1][1]!=1:
                raise AssertionError(('nonintegral L coordinate canary',index,target,value))
            if (value[0][0],value[1][0])!=direct.get(target,(0,0)):
                raise AssertionError(('full L-coordinate mismatch',index,target))
    determinant=(columns[29][0][0][0]*columns[90][1][0][0]
                 -columns[90][0][0][0]*columns[29][1][0][0])
    if not determinant:raise AssertionError('two scalar target coordinates')
    basis=json.loads(kernel.OUT.read_text())['basis']
    residuals=[]
    for vector in basis:
        row=[]
        for k in range(2):
            value=sum(Fraction(column[k][0][0],column[k][0][1])*coefficient
                      for column,coefficient in zip(columns,vector))
            imag=sum(Fraction(column[k][1][0],column[k][1][1])*coefficient
                     for column,coefficient in zip(columns,vector))
            row.append([[value.numerator,value.denominator],
                        [imag.numerator,imag.denominator]])
        residuals.append(row)
    report={'schema':'direct-splitting-fourform330-320-theta6-L-two-coordinate-v1',
            'passed':True,'targets':list(TARGETS),
            'columns':columns,'source_labels':labels,
            'candidate_records':candidate_records,
            'two_coordinate_example_columns':[29,90],
            'two_coordinate_determinant':determinant,
            'selected_kernel_L_residuals':residuals,
            'nonzero_selected_kernel_vectors':sum(
                any(pair[0][0] or pair[1][0] for pair in row)
                for row in residuals),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (lowering.OUT,lowering.PAYLOAD,kernel.OUT,
                                     cd.GAMMA,cd.SCREEN)},
            'boundary':'Two exact coordinates span the 2D Spin9-singlet theta4 L330 target, provided the source and L operator are equivariant. This tests all23 selected-row P320 kernel vectors. Full projected-D kernel verification is separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'determinant':determinant,'nonzero_kernel':report['nonzero_selected_kernel_vectors'],
                      'candidate_records':candidate_records}))


if __name__=='__main__':main()
