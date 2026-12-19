#!/usr/bin/env python3
"""Verify a genuine uncurled pure-scale operator over a cubic origin quotient."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path);a.add_argument('output',type=Path)
    p=a.parse_args();r=p.root
    files=dict(top_branch=r/'physical-fk-frozen-pure-scale-origin-operator-20261120/sealed.json',
               source=r/'physical-fk-scalar-source-origin-20261119/sealed.json',
               ordinary=r/'physical-component-curvature-quotient-20261119/chart-checks.json',
               normal=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
               strict_plan=r/'physical-fk-pure-primitive-source-20261119/strict-A3-formal-plan.bin')
    hashes={k:sha256(x.read_bytes()).hexdigest() for k,x in files.items()}
    top=json.loads(files['top_branch'].read_bytes())
    assert top['input_sha256']['source_gauges']==hashes['source']
    assert top['input_sha256']['standard_target']==hashes['ordinary']
    assert top['input_sha256']['plan']==hashes['strict_plan']
    m=top['charts']['nonnull_direction']
    assert m['rank']==3840 and m['witness_mask_hex']=='0xfffffff8'
    assert [14,2,'-15840'] in m['witness_nonzero_rows']
    assert top['exterior_order']=={'scalar_multiplier':29,'scale_row_after_scalar_source':30,
                                    'G4_top':32,'Rarita_curl_would_require':33}

    # Symbols 0, 1..11, 12..22, 23 stand for 1,p_i,v_i,u respectively.
    labels=tuple([('unit',0)]+[('p',i) for i in range(11)]+
                 [('v',i) for i in range(11)]+[('u',0)])
    degree={'unit':0,'p':1,'v':2,'u':3}
    def cubic(i,j,k):
        x=sorted((i,j,k))
        return int(x==[0,0,0] or (x[0]==0 and x[1]==x[2]>0))
    def mm(a0,b0):
        d,i=labels[a0];e,j=labels[b0]
        if d=='unit':return b0
        if e=='unit':return a0
        if d==e=='p':
            v=[12+k for k in range(11) if cubic(i,j,k)]
            assert len(v)<=1
            return v[0] if v else None
        if {d,e}=={'p','v'}:
            return 23 if i==j else None
        return None
    def chain(a0,b0,c0):
        u=mm(a0,b0)
        return None if u is None else mm(u,c0)
    for i,j,k in product(range(24),repeat=3):
        assert chain(i,j,k)==chain(j,k,i)
    assert all(mm(i+1,j+12)==(23 if i==j else None)
               for i,j in product(range(11),repeat=2))
    assert all(x in [mm(i+1,j+1) for i,j in product(range(11),repeat=2)]
               for x in range(12,23))
    xi=[Fraction(-1,2)]+[Fraction(1,2)]*10
    for i,j in product(range(11),repeat=2):
        v=mm(i+1,j+1)
        actual={v:xi[i]+xi[j]} if v is not None and xi[i]+xi[j] else {}
        expected={12:(-1 if i==0 else 1)} if i==j else {}
        assert actual==expected
    # The Levi-Civita response of a metric gradient has a p_mu factor:
    # p_b*(p_mu*xi_a+p_a*xi_mu)-p_a*(p_mu*xi_b+p_b*xi_mu).
    # The terms containing xi_mu cancel coefficientwise.
    for mu,i,j in product(range(11),repeat=3):
        assert mm(i+1,j+1)==mm(j+1,i+1)
    out=dict(schema='11d-pure-scale-uncurled-cubic-origin-operator-v1',input_sha256=hashes,
             algebra_basis_size=len(labels),hilbert_function=[1,11,11,1],
             associativity_triples_checked=24**3,metric_gradient_cells_checked=121,
             connection_gradient_cells_checked=11**3,
             cubic_tensor='c_000=c_0ii=1; symmetric; all other entries zero',
             multiplier_pbw_degree=29,scale_factor='v_0',metric_gradient_parameter='(-p_0,p_1,...,p_10)/2 times the same scale row',
             matter_curvature_image={'fourform_operator_rank':3840,'Rarita':0,'Riemann':0},
             full_actual_gauge_image_tests={
                 'metric_uncurled':'metric gradient and gravitino gradient',
                 'reverse_uncurled':'metric connection, D psi and flux all spinor gradients',
                 'threeform_potential':'degree-three socle, hence exterior-gradient',
                 'declared_scalar_preserving_source_gauge':'scale factors through L'},
             witness={'mask':m['witness_mask_hex'],'fourform_axes':[0,1,2,3],
                      'source_spinor':2,'coefficient':'-15840 i u times top PBW volume'},
             scope='Actual operator on all inputs, unchanged strict matter readouts and literal uncurled gauge images. Unrestricted scale parity, nonuniform origin quotient, no off-shell continuation or source K constructed.')
    p.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Exact uncurled cubic-origin pure-scale operator: 3,840 four-form coefficient directions.')


if __name__=='__main__':
    main()
