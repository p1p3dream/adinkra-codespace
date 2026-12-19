#!/usr/bin/env python3
"""Exact top-exterior pure-scale curvature on two square-zero momentum lines."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct

from check_frozen_null_source_high_grades import scalar_templates
from verify_physical_flat_normal_carrier_bound import weyl_dim


FULL=(1<<32)-1
PLAN_SHA='39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80'


def labels(mask):
    return [i for i in range(mask.bit_length()) if mask>>i&1]


def mask(seq):
    return sum(1<<i for i in seq)


def add(z,k,v):
    u=z.get(k,0)+v
    if u:
        z[k]=u
    else:
        z.pop(k,None)


def ordered_top(pair,rest,k):
    # The leading Weyl word order in this plan is descending.
    assert not (pair&rest or pair>>k&1 or rest>>k&1)
    assert (pair|rest|1<<k)==FULL
    inv=sum(a<b for a in labels(pair) for b in (*labels(rest),k))
    inv+=sum(a<k for a in labels(rest))
    return (-1)**inv


def direct_scale_leading(cl,wire):
    """Independently expand kind 2 from the packed literal table."""
    assert wire[:8]==b'FKSTRA31' and len(wire)==12+28*45705
    assert struct.unpack_from('<i',wire,8)[0]==45705
    gamma=cl['gamma_columns']
    data={}
    for m,kind,K,L,v,a,c in struct.iter_unpack('<7i',wire[12:]):
        if kind!=2:
            continue
        for s in range(32):
            d,sg=cl['C_inverse_columns'][s]
            sg=-sg
            for x in reversed(labels(K)):
                d,e=gamma[x][d]
                sg*=e*(-1 if x==0 else 1)
            if s!=d:
                add(data.setdefault(m,{}),mask((d,s)),11*c*sg*(-1 if d<s else 1))
    return data


def transverse(data,null):
    out={}
    for m,col in data.items():
        if not m&1:
            dst,sg=m,1
        elif null and not m&2:
            dst,sg=(m^1)|2,-1
        else:
            continue
        z=out.setdefault(dst,{})
        for p,x in col.items():
            add(z,p,sg*x)
    assert len(out)==120 and all(q.bit_count()==3 and not q&1 for q in out)
    return out


def rank_columns(rows,p=None):
    piv={}
    for v0 in rows:
        if p is None:
            v={i:Fraction(x) for i,x in v0.items()}
        else:
            v={i:x%p for i,x in v0.items() if x%p}
        while v:
            x=min(v)
            if x in piv:
                s=v[x]
                for y,c in piv[x].items():
                    b=v.get(y,0)-s*c
                    if p is not None:
                        b%=p
                    if b:
                        v[y]=b
                    else:
                        v.pop(y,None)
            else:
                fac=1/v[x] if p is None else pow(v[x],-1,p)
                piv[x]={y:z*fac if p is None else z*fac%p for y,z in v.items()}
                break
    return len(piv)


def one_chart(A,null):
    Q=transverse(A,null)
    blocks=[[] for _ in range(32)]
    witnesses={}
    for m,terms in sorted(Q.items()):
        offsets={labels(pair)[0]^labels(pair)[1] for pair in terms}
        assert len(offsets)==1
        for s in range(32):
            row={}
            for pair,c in terms.items():
                if pair>>s&1:
                    continue
                comp=pair|(1<<s)
                rest=FULL^comp
                row[comp]=ordered_top(pair,rest,s)*c
                witnesses.setdefault(comp,[]).append([m,s,row[comp]])
            blocks[next(iter(offsets))^s].append(row)
    assert [len(rows) for rows in blocks]==[120]*32
    ranks=[]
    for rows in blocks:
        ints=rank_columns(rows,257)
        check=rank_columns(rows,509)
        assert ints==check
        if ints<len(rows):
            assert rank_columns(rows)==ints
        ranks.append(ints)
    w=min(witnesses)
    nz=witnesses[w]
    assert nz and (FULL^w).bit_count()==29
    return dict(row_count=120*32,multiplier_columns=4960,
        xor_block_characteristic_zero_ranks=ranks,rank=sum(ranks),
        witness_mask_hex=hex(FULL^w),witness_complement=labels(w),
        witness_nonzero_rows=[[m,s,str(Fraction(z,2))] for m,s,z in nz])


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path);a.add_argument('output',type=Path)
    p=a.parse_args()
    r=p.root
    d=r/'physical-fk-pure-primitive-source-20261119'
    f=dict(plan=d/'strict-A3-formal-plan.bin',clifford=d/'null-clifford-section-complete-fixture.json',
           source_gauges=r/'physical-fk-scalar-source-origin-20261119/sealed.json',
           standard_target=r/'physical-component-curvature-quotient-20261119/chart-checks.json',
           vertex_bound=r/'physical-fk-corrected-77-global-vertex-bound-20261120/sealed.json')
    hs={k:sha256(x.read_bytes()).hexdigest() for k,x in f.items()}
    assert hs['plan']==PLAN_SHA
    assert json.loads(f['vertex_bound'].read_bytes())['input_sha256']['source_gauges']==hs['source_gauges']
    nonnull=json.loads(f['standard_target'].read_bytes())['chart_checks'][0]
    assert nonnull['p']==[1]+[0]*10 and nonnull['ordinary_euler_ranks'][2]==320
    assert nonnull['ordinary_euler_kernel_mod_gauge'][2]==0
    cl=json.loads(f['clifford'].read_bytes())
    plan=f['plan'].read_bytes()
    A=direct_scale_leading(cl,plan)
    original=scalar_templates(cl,plan)
    assert A=={m:{w:z for (_,w),z in terms.items() if w.bit_count()==2} for m,terms in original.items()}
    assert len(A)==165 and sum(map(len,A.values()))==2640
    charts={'nonnull_direction':one_chart(A,False),'null_direction':one_chart(A,True)}
    assert charts['nonnull_direction']['rank']==3840
    assert charts['null_direction']['rank']==3824
    assert weyl_dim((1,1,1,1),True)==3840-3824==16
    out=dict(schema='11d-fixed-corrected-77-pure-scale-square-zero-origin-operator-v1',
        input_sha256=hs,scale_quadratic_symbol_words=2640,charts=charts,
        exterior_order={'scalar_multiplier':29,'scale_row_after_scalar_source':30,
                        'G4_top':32,'Rarita_curl_would_require':33},
        null_chart_cokernel_transverse_spinor_multiplicity=1,
        even_scalar_multiplier_nonnull_first_order_curvature_possible=False,
        witness_coefficient_convention='reported rational value is imaginary part of the t coefficient of the top descending PBW word',
        scope='Zero frame, arbitrary independent scale with unrestricted PBW parity. Actual operator curvature on the square-zero base, not only a restricted source field solution. Ordinary curvature Euler, unchanged descendant and source gauge descent, not uncurled potential relations or full off-shell closure.')
    p.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print({k:(v['rank'],v['witness_nonzero_rows'][0]) for k,v in charts.items()})


if __name__=='__main__':
    main()
