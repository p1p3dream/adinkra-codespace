#!/usr/bin/env python3
"""Complete 30-channel quartic-theta derivative image for W320 first lifting."""
import gzip
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as abstract
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import p06_grade24_h3_type768_highest_gate as spin
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta4_image.json'
LABELS=('36','84p','84n','126')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(values):
    if len(set(values))!=len(values):return 0
    return -1 if sum(values[i]>values[j] for i in range(len(values))
                     for j in range(i+1,len(values)))&1 else 1


def gaussian(value):
    a,b=int(round(value.real)),int(round(value.imag))
    if complex(a,b)!=value:raise AssertionError('non-Gaussian coefficient')
    return a,b


def inverse_form_metric(ext):
    paired=tuple(sorted(8-i for i in ext))
    gram=(-1 if len(ext)*(len(ext)-1)//2&1 else 1)
    for i in ext:gram*=4 if i==4 else 2
    if 32%gram:raise AssertionError('nonintegral form metric')
    return paired,32//gram


def vector_transport(ext,branch):
    out=defaultdict(complex)
    for choices in itertools.product(*(adapter.vector_numerators(i) for i in ext)):
        axes=tuple(2+x for x,_ in choices)
        if branch=='36':
            options=[((0,1)+axes,-1)]
        elif branch=='84p':
            options=[((0,)+axes,1),((1,)+axes,1)]
        elif branch=='84n':
            options=[((0,)+axes,1),((1,)+axes,-1)]
        else:
            options=[(axes,2)]
        value=1
        for _,coefficient in choices:value*=coefficient
        for indices,coefficient in options:
            orientation=sign(indices)
            if orientation:out[tuple(sorted(indices))]+=orientation*coefficient*value
    return {key:value for key,value in out.items() if value}


def spinor_maps(g,c,phase,t):
    dual=np.zeros((16,16),dtype=complex)
    charge=np.zeros((16,16),dtype=complex)
    for i,(j,value) in enumerate(t[:16]):
        dual[j,i]=value*phase[i]
        charge[j,i]=value
    # The archived T*phase map carries the abstract dual spinor. A theta
    # coefficient needs the primal Spin9 spinor, so insert its charge form.
    radical=dual@charge
    active=g[6][16:,:16]@radical
    maps=[]
    for matrix,offset in ((radical,0),(active,16)):
        rows=[]
        for i in range(16):
            entries=[(offset+j,gaussian(matrix[j,i])) for j in range(16) if matrix[j,i]]
            if len(entries)!=1:raise AssertionError('split spinor monomial join')
            rows.append(entries[0])
        maps.append(rows)
    # The null-leg gamma must intertwine the two physical spinor halves.
    h=scalar.frame()[2]
    bridge=g[6][16:,:16]
    for r in range(9):
        for s in range(r+1,9):
            K=-(h[r]@h[s]).T
            if np.any(K[16:,16:]@bridge-bridge@K[:16,:16]):
                raise AssertionError('active/radical Spin9 join')
    vector=np.zeros((9,9),dtype=complex)
    for i in range(9):
        for j,value in adapter.vector_numerators(i):vector[j,i]=value
    inverse=np.linalg.inv(vector)
    for root in range(4):
        abstract_vector=np.zeros((9,9),dtype=complex)
        abstract_spinor=np.zeros((16,16),dtype=complex)
        for i in range(9):
            moved=spin.vector_raise(i,root)
            if moved is not None:abstract_vector[moved[0],i]=moved[1]
        for i in range(16):
            moved=spin.spin_raise(i,root)
            if moved is not None:abstract_spinor[moved,i]=1
        action=vector@abstract_vector@inverse
        physical=sum((action[i,j]/2*h[i]@h[j]
                      for i in range(9) for j in range(i+1,9)),
                     np.zeros((32,32),dtype=complex))
        if (np.any(physical[:16,:16]@radical-radical@abstract_spinor)
                or np.any(physical[16:,16:]@active-active@abstract_spinor)):
            raise AssertionError('primal spinor Chevalley join')
    return maps


def source_column(rows,exts,external_standard,spinor):
    out=defaultdict(complex)
    ext_index={ext:i for i,ext in enumerate(exts)}
    for ext in exts:
        paired,metric=inverse_form_metric(ext)
        records=rows[ext_index[paired]]
        transformed=external_standard[ext]
        for radical,active,numerator,denominator in records:
            coefficient=metric*numerator/denominator
            mapped=[spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels=tuple(i for i,_ in mapped)
            orientation=sign(labels)
            if not orientation:raise AssertionError('spinor labels collided')
            for _,value in mapped:coefficient*=complex(*value)
            mask=sum(1<<i for i in labels)
            for form,value in transformed.items():
                out[(form,mask)]+=orientation*coefficient*value
    return {key:value for key,value in out.items() if value}


def projected_derivative(source,actions,dual_gamma,metric):
    out=defaultdict(complex)
    for (ext,mask),value in source.items():
        for beta in range(32):
            if not(mask>>beta&1):continue
            parity=-1 if (mask&((1<<beta)-1)).bit_count()&1 else 1
            triple=mask^(1<<beta)
            for a,alpha,coefficient in actions[ext][beta]:
                out[(triple,a,alpha)]+=value*parity*coefficient
    triples=sorted({x[0] for x in out})
    result={}
    for triple in triples:
        vec=[np.array([out.get((triple,a,alpha),0)
                       for alpha in range(32)],dtype=complex) for a in range(11)]
        trace=sum((metric[a]*dual_gamma[a]@vec[a] for a in range(11)),
                  np.zeros(32,dtype=complex))
        for a in range(11):
            projected=11*vec[a]-dual_gamma[a]@trace
            indices=tuple(i for i in range(32) if triple>>i&1)
            for alpha,value in enumerate(projected):
                if value:result[(a,alpha,indices)]=gaussian(value)
    return result


def rank_mod(columns,prime):
    basis={}
    for column in columns:
        vector={(key,component):value%prime for key,pair in column.items()
                for component,value in enumerate(pair) if value%prime}
        while vector:
            pivot=min(vector);old=basis.get(pivot)
            if old is None:
                inv=pow(vector[pivot],-1,prime)
                basis[pivot]={k:v*inv%prime for k,v in vector.items()};break
            factor=vector[pivot]
            vector={k:(vector.get(k,0)-factor*old.get(k,0))%prime
                    for k in set(vector)|set(old)}
            vector={k:v for k,v in vector.items() if v}
    return len(basis),sorted(basis)


def determinant_mod(matrix,prime):
    a=[[value%prime for value in row] for row in matrix]
    result=1
    for i in range(len(a)):
        pivot=next((j for j in range(i,len(a)) if a[j][i]),None)
        if pivot is None:return 0
        if pivot!=i:
            a[i],a[pivot]=a[pivot],a[i];result=-result
        value=a[i][i];result=result*value%prime
        inverse=pow(value,-1,prime)
        for j in range(i+1,len(a)):
            factor=a[j][i]*inverse%prime
            if factor:
                for k in range(i,len(a)):
                    a[j][k]=(a[j][k]-factor*a[i][k])%prime
    return result%prime


def determinant_exact(matrix):
    """Integer Bareiss determinant of the compact witness."""
    a=[list(row) for row in matrix]
    n=len(a)
    sign=1
    previous=1
    for k in range(n-1):
        pivot=next((j for j in range(k,n) if a[j][k]),None)
        if pivot is None:return 0
        if pivot!=k:
            a[k],a[pivot]=a[pivot],a[k]
            sign=-sign
        value=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator=value*a[i][j]-a[i][k]*a[k][j]
                if numerator%previous:raise AssertionError('Bareiss exact division')
                a[i][j]=numerator//previous
            a[i][k]=0
        previous=value
    return sign*a[-1][-1]


def main():
    with gzip.open(abstract.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    abstract_receipt=json.loads(abstract.OUT.read_text())
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();t=cd.charge_dual();spinor=spinor_maps(g,c,phase,t)
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    allforms=list(itertools.combinations(range(11),4))
    actions={}
    for ext in allforms:
        _,U=jet.matrices(gamma,c,metric,ext)
        by_beta=[]
        for beta in range(32):
            by_beta.append([(a,alpha,complex(U[a][alpha,beta]))
                            for a in range(11) for alpha in range(32)
                            if U[a][alpha,beta]])
        actions[ext]=by_beta
    images=[];labels=[];source_support=[]
    for branch in LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=abstract.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:vector_transport(ext,branch) for ext in exts}
        copies=abstract_receipt['modules'][label]['copy_labels']
        for j,(radical_degree,copy) in enumerate(copies):
            records=[row[j] for row in payload[label]]
            source=source_column(records,exts,transformed,spinor)
            image=projected_derivative(source,actions,dual_gamma,metric)
            source_support.append(len(source));images.append(image)
            labels.append([branch,radical_degree,copy])
    if len(images)!=30:raise AssertionError('30 source channels')
    psource=low.channel_sources(g,c,h);old_receipt=json.loads(low.OUT.read_text())
    momentum=c@g[1];defects=[]
    for coefficients in old_receipt['kernel_basis']:
        source=lift.source_matrices(psource,coefficients)
        _,image=lift.defect(source,gamma,c,metric,dual_gamma,momentum)
        defects.append(image)
    ranks={str(p):{'corrections':rank_mod(images,p)[0],
                   'with_two_defects':rank_mod(images+defects,p)[0]}
           for p in (65521,65537)}
    if any(row['corrections']>28 for row in ranks.values()):
        raise AssertionError('Spin9 target-singlet capacity 28')
    _,pivots=rank_mod(images+defects,65521)
    chosen=[]
    for j,column in enumerate(images+defects):
        if rank_mod([images[i] if i<30 else defects[i-30]
                     for i in chosen]+[column],65521)[0]>len(chosen):
            chosen.append(j)
    if len(chosen)!=len(pivots):raise AssertionError('independent column count')
    witness_matrix=[[((images+defects)[j]).get(key[0],(0,0))[key[1]]
                     for j in chosen] for key in pivots]
    determinant=determinant_mod(witness_matrix,65521)
    if not determinant:raise AssertionError('compact augmented determinant')
    exact_determinant=determinant_exact(witness_matrix)
    if exact_determinant%65521!=determinant:raise AssertionError('determinant mismatch')
    rows=defaultdict(dict)
    for column,values in enumerate(images+defects):
        for key,pair in values.items():
            for component,value in enumerate(pair):
                if value:rows[(key,component)][column]=value
    exact_rank,kernel=exact_kernel(rows,32)
    if exact_rank!=ranks['65521']['with_two_defects']:
        raise AssertionError('exact/modular rank mismatch')
    full_minor_rows=[[column.get(key[0],(0,0))[key[1]]
                      for column in images+defects] for key in pivots]
    dual_rows=defaultdict(dict)
    for j in range(30):
        for i,row in enumerate(full_minor_rows):
            if row[j]:dual_rows[j][i]=row[j]
    dual_rank,dual_kernel=exact_kernel(dual_rows,len(pivots))
    if dual_rank!=25 or len(dual_kernel)!=1:
        raise AssertionError('compact source dual separator')
    separator=dual_kernel[0]
    obstruction=[sum(separator[i]*full_minor_rows[i][j]
                     for i in range(len(pivots))) for j in (30,31)]
    scalar_values=[2112,6336]
    determinant_scalar_obstruction=(scalar_values[0]*obstruction[1]
                                    -scalar_values[1]*obstruction[0])
    if obstruction==[0,0] or determinant_scalar_obstruction:
        raise AssertionError('leading scalar/obstruction line mismatch')
    defect_projection=rank_mod([
        {(0,): (vector[30],vector[31])} for vector in kernel
        if vector[30] or vector[31]],65521)[0]
    report={'schema':'direct-splitting-fourform330-d1-320-theta4-image-v2-primal',
            'passed':True,'source_channel_labels':labels,
            'source_support':source_support,'derivative_image_support':[len(x) for x in images],
            'defect_support':[len(x) for x in defects],
            'modular_ranks':ranks,
            'compact_rank_witness':{'rows':[[key[0][0],key[0][1],list(key[0][2]),key[1]]
                                          for key in pivots],
                                    'columns':chosen,
                                    'matrix_rows_all_32_columns':full_minor_rows,
                                    'determinant_mod_65521':determinant,
                                    'exact_determinant':str(exact_determinant)},
            'exact_rank':exact_rank,'exact_kernel_basis':kernel,
            'defect_projection_rank_mod_65521':defect_projection,
            'leading_scalar_values':scalar_values,
            'compact_dual_source_separator':separator,
            'defect_obstruction_values':obstruction,
            'scalar_obstruction_2x2_determinant':determinant_scalar_obstruction,
            'boundary':'Primal-corrected 30-copy quartic source at null p. Image rank is bounded by the 28-dimensional Spin9 target singlet. The augmented rank tests whether the two theta² momentum defects survive modulo quartic corrections. C_sigma, higher leading grades, Fhat and physical head remain open.',
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (abstract.OUT,abstract.PAYLOAD,low.OUT,lift.OUT,cd.GAMMA,cd.SCREEN)}}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'ranks':ranks,'determinant_mod_65521':determinant,
                      'max_source_support':max(source_support),
                      'max_image_support':max(len(x) for x in images)}))


if __name__=='__main__':main()
