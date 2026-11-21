#!/usr/bin/env python3
"""Find a literal frozen top coefficient seed for the degree-two Maxwell generator."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import struct

from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import add, axpy
from verify_component_curvature_chart import PAIRS, riemann
from verify_descendant_prolongation_certificate import sha

PLAN_SHA='39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80'
FIXTURE_SHA='869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'
P=257
FULL=(1<<32)-1
forms=[sum(1<<j for j in ix) for ix in combinations(range(11),3)]


def bank(fixture,plan):
    assert sha(fixture)==FIXTURE_SHA
    cl=json.loads(fixture.read_text())
    gamma=cl['gamma_columns']
    # Both the typed source transport and Gamma_K C in the Rust emitter
    # use the real charge, which is the negative of the pinned C inverse.
    charge=[(j,-c) for j,c in cl['C_inverse_columns']]
    assert all(charge[j][0]!=j for j in range(32))
    def GC(m,s):
        j,c=charge[s]
        for a in range(10,-1,-1):
            if m>>a&1:
                j,e=gamma[a][j]; c*=e*(-1 if not a else 1)
        return j,c
    G={(m,s):GC(m,s) for m in range(1<<11) for s in range(32)}
    raw=plan.read_bytes()
    assert sha(plan)==PLAN_SHA and raw[:8]==b'FKSTRA31'
    records=list(struct.iter_unpack('<7i',raw[12:]))
    assert len(records)==45705
    # map [(v,s)][derivative triple mask] -> sparse three-form row.
    A=defaultdict(lambda:defaultdict(dict))
    for m,kind,k,l,v,axis,mul in records:
        if kind!=0:continue
        row=forms.index(m)
        for s in range(32):
            f,cf=G[l,s]
            for e in range(32):
                d,cd=G[k,e]
                if len({d,e,f})!=3:continue
                inv=int(d>e)+int(d>f)+int(e>f)
                key=(1<<d)|(1<<e)|(1<<f)
                add(A[v,s][key],row,2*mul*cf*cd*(-1)**inv)
    def typed(v,s):
        j,e=gamma[v][s]
        k,g=gamma[0][j]
        ss,x=charge[s]; tt,y=charge[k]
        return ((v,ss,x),(0,tt,-e*g*y))
    return A,typed


def one_column(A,typed,j):
    v,s,m=j
    out={}
    for a,b,x in typed(v,s):
        for k,y in A[a,b].get(m,{}).items():
            add(out,k,x*y)
    order=sum(i-(m&((1<<i)-1)).bit_count() for i in range(32) if m>>i&1)
    return {k:v*(-1)**order for k,v in out.items() if v}


def stage(fixture,plan,out):
    out.mkdir(parents=True,exist_ok=True)
    A,typed=bank(fixture,plan)
    pivots={}
    columns=[]
    indices=[]

    def retain(j,column):
        row={k:v%P for k,v in column.items() if v%P}
        while row:
            p=min(row)
            if p not in pivots:
                inv=pow(row[p],-1,P)
                pivots[p]={k:v*inv%P for k,v in row.items()}
                columns.append(column)
                indices.append(j)
                return
            for k,v in pivots[p].items():
                if k==p:
                    continue
                w=(row.get(k,0)-row[p]*v)%P
                if w:
                    row[k]=w
                else:
                    row.pop(k,None)
            del row[p]

    for v in range(1,11):
        for s in range(32):
            c=typed(v,s)
            addresses=set().union(*(A[a,b] for a,b,_ in c))
            for m in sorted(addresses):
                j=(v,s,m)
                column=one_column(A,typed,j)
                if column:
                    retain(j,column)
                if len(columns)==165:
                    break
            if len(columns)==165:
                break
        if len(columns)==165:
            break
    assert len(columns)==165

    # Redo the minor over Q and retain the exact change of basis. By using
    # normalized sparse pivot rows this also emits a compact literal source.
    exact={}
    for j,column in enumerate(columns):
        col=dict(column)
        combo={j:1}
        while col:
            k=min(col)
            if k not in exact:
                x=Fraction(1)/col[k]
                exact[k]=({i:x*z for i,z in col.items()},
                          {i:x*z for i,z in combo.items()})
                break
            a,b=exact[k]
            z=-col[k]
            axpy(col,a,z)
            axpy(combo,b,z)
    assert len(exact)==165

    def package(j):
        v,s,m=indices[j]
        return dict(spatial_vector=v,fundamental_spinor=s,source_weyl_mask=FULL^m,
                    derivative_triple_mask=m,
                    twice_literal_A3_column={forms[k]:z for k,z in columns[j].items()})
    C=(0,1,2,3)
    source=[]
    for k,a in enumerate(C):
        m=sum(1<<j for j in C if j!=a)
        j=forms.index(m)
        target=2*(-1)**(k+(a==0))
        x,ans={j:target},{}
        while x:
            e=min(x)
            col,combo=exact[e]
            z=x[e]
            axpy(x,col,-z)
            axpy(ans,combo,z)
        replay={}
        for u,z in sorted(ans.items()):
            axpy(replay,columns[u],z)
            source.append(dict(column_index=u,momentum_axis=a,
                               numerator=z.numerator,denominator=z.denominator))
        assert replay=={j:target}
    M=dict(schema='11d-frozen-Maxwell-pure-top-seed-stage-v2',prime=P,
           input_sha256=dict(Clifford=sha(fixture),literal_A3_plan=sha(plan)),
           shape=coo(out/'top-seed.coo',columns,165),
           independent_elementary_seed_columns=[package(j) for j in range(165)],
           fixed_Maxwell_constant_fourform_axes=C,
           normalized_polynomial_source_terms=source)
    (out/'manifest.json').write_text(json.dumps(M,indent=2,sort_keys=True)+'\n')


def seal(manifest,gpu,output):
    M=json.loads(manifest.read_text())
    D=json.loads(gpu.read_text())
    a=M['shape']
    assert D['manifest_sha256']==sha(manifest) and D['input_sha256']==a['sha256']
    assert (D['rank'],D['rows'],D['columns'],D['prime'])==(165,165,165,257)
    assert len(B:=M['independent_elementary_seed_columns'])==165
    x=M['normalized_polynomial_source_terms']
    assert {v['momentum_axis'] for v in x}=={0,1,2,3}
    assert all(v['source_weyl_mask'].bit_count()==29 for v in B)
    for a in range(4):
        total={}
        for z in x:
            if z['momentum_axis']==a:
                axpy(total,B[z['column_index']]['twice_literal_A3_column'],
                     Fraction(z['numerator'],z['denominator']))
        assert total=={str(15^(1<<a)):2*(-1)**(a+(a==0))}
    output.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-pure-top-seed-v2',
         inputs_sha256=dict(manifest=sha(manifest),GPU=sha(gpu)),
         literal_degree_zero_top_A3_rank_on_frame_exterior_29=165,
         source_for_fixed_degree_two_Maxwell_generator=[
             dict(z, **{k:v for k,v in B[z['column_index']].items()
                        if k!='twice_literal_A3_column'}) for z in x],
         top_ordinary_curvatures_are_metric_zero_Maxwell_EI_Rarita_zero=True,
         selected_equations_on_all_lower_PBW_bands_verified=False,
         scope='This is an exact pure top-readout preimage in the literal source. It is not yet a lift from the selected physical equation kernel.'),
         indent=2,sort_keys=True)+'\n')


def metric_canary(sealed, fixture, output):
    """Replay the highest metric band of this seed using the literal Eq. (25)."""
    seed=json.loads(sealed.read_text())
    metric=json.loads(fixture.read_text())
    assert metric['h_component_labels'][:3]==[[0,0],[0,1],[0,2]]
    linear=defaultdict(dict)
    for x in seed['source_for_fixed_degree_two_Maxwell_generator']:
        m=x['source_weyl_mask']
        j=(x['spatial_vector']-1)*32+x['fundamental_spinor']
        c=Fraction(x['numerator'],x['denominator'])
        for d,k,(a,b,u,v) in metric['typed_H_columns'][j]:
            assert a==0 and b==1
            if not (m>>d)&1:
                add(linear[x['momentum_axis'],m|(1<<d)],k,c*Fraction(u,v)*(-1)**(
                    (m&((1<<d)-1)).bit_count()))
    # Only the uncontracted DH term can have exterior degree 30. The metric
    # fixture is purely imaginary; carry the common i outside all operations.
    anchors=[]
    for a in range(1,11):
        for sign in (1,-1):
            p=tuple(1 if j==0 else sign if j==a else 0 for j in range(11))
            fields=defaultdict(dict)
            for (b,m),h in linear.items():
                axpy(fields[m],h,p[b])
            res=[(m,ij,c) for m,h in sorted(fields.items()) for ij,c in riemann(p,h).items()]
            example=None
            if res:
                m,(i,j),c=res[0]
                example=dict(word_mask=m,index_pairs=[PAIRS[i],PAIRS[j]],
                             imaginary_rational=str(c))
            anchors.append(dict(anchor=p,nonzero_Riemann_coefficients=len(res),
                                first_nonzero=example))
    assert any(a['nonzero_Riemann_coefficients'] for a in anchors)
    output.write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-pure-top-seed-metric-canary-v1',
        input_sha256=dict(sealed=sha(sealed),Eq25_metric_fixture=sha(fixture)),
        anchors=anchors,
        exterior_grade=30,
        scope=('This particular top seed fails the required zero cross-curvature '
               'condition. Source corrections with zero top readout remain possible.')),
        indent=2,sort_keys=True)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    for mode,keys in (('stage',('fixture','plan','out')),('seal',('manifest','gpu','out')),
                      ('metric-canary',('sealed','fixture','out'))):
        a=s.add_parser(mode)
        for k in keys:a.add_argument(k,type=Path)
    z=p.parse_args()
    if z.mode=='stage':stage(z.fixture,z.plan,z.out)
    elif z.mode=='seal':seal(z.manifest,z.gpu,z.out)
    else:metric_canary(z.sealed,z.fixture,z.out)


if __name__=='__main__':
    main()
