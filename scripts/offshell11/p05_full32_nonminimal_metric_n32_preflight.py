#!/usr/bin/env python3
"""Bounded, factorized N[3,2] preflight with known all-attached term."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json,subprocess,tempfile
import numpy as np

import p05_full32_nonminimal_metric_mixed_t6h2 as R
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_n22_stream as F
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=R.P,R.DIR
FILES={
 'p05_full32_nonminimal_metric_n22_stream-20261203.json':
  '8909a1b63aa4c12391f9da5fc64fc6287547b7869e1c6dd0276e5fbb3533e0ba',
 'p05_full32_nonminimal_metric_single_plane-20261203.json':
  '3aee6807fd0c364389306b290361228371a225501f4135154579a0d05e3884b6',
}
CAP=450000


def rp(x):
    x=Q(x)
    return x.numerator*pow(x.denominator,-1,P)%P


def coefficient_poly_order2():
    # 15 -10*C/9 + 2*C(C-9)/(9*11)
    return [Q(15),-Q(10,9)-Q(18,99),Q(2,99)]


def coefficient_poly_order3():
    # 20-20*C/9 +8*C(C-9)/(9*11) -(4/3)*C(C-9)(C-20)/(9*11*13)
    d=Q(4,3*9*11*13)
    return [Q(20),-Q(20,9)-Q(72,99)-180*d,Q(8,99)+29*d,-d]


def build(G):
    group,ker=R.group(G)
    seed=F.seed_quotient(group,ker)
    assert len(seed)==4
    rows=[(len(group),len(ker))]
    for p,s in group:rows+=list(zip(p,s))
    rows += [(k,) for k in ker]
    counts=[]
    for i in (0,1):
        a=Counter()
        for j in range(2,11):
            M=G[i]@G[j]
            p,s=R.moves(M)
            for k,l in product(range(32),repeat=2):
                a[k,l,p[k],p[l]]+=s[k]*s[l]*(-1 if i==0 else 1)
        # -sum spin generators squared: pair coefficient -1/2,
        # diagonal single-slot coefficient 9*12/4=27.
        vals=[k+(rp(-Q(v,2)),) for k,v in sorted(a.items()) if v]
        rows.append((len(vals),))
        rows+=vals
        counts.append(len(vals))
    rows.append((len(seed),))
    rows.extend(k+(c,) for k,c in sorted(seed.items()))
    rows+= [tuple(map(rp,coefficient_poly_order2())),tuple(map(rp,coefficient_poly_order3()))]
    return '\n'.join(' '.join(map(str,r)) for r in rows)+'\n',counts


def main():
    rs={}
    for f,h in FILES.items():
        dat=(DIR/f).read_bytes()
        assert sha256(dat).hexdigest()==h
        rs[f]=json.loads(dat)
    n22,one=rs.values()
    assert n22['switch_rule_partial_sum']==14564
    folder='h_spinor_1760_physical_join_v1'
    fn='device_report.json.basis.bin'
    assert sha256((A.R/folder/fn).read_bytes()).hexdigest()==A.BINDS[f'{folder}/{fn}']
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
    # Count slot role patterns, not estimated from a prior coefficient.
    seed=next(iter(S.initial()))
    masks=[sum(1<<j for j in q) for q in combinations(range(12),6)]
    bs=[sum(1<<j for j in q) for q in combinations(range(12),4)]
    pattern=Counter()
    for a,b in product(masks,bs):
        o=a^b
        if o&((1<<11)|7):continue
        if sum((1 if seed[j]<16 else -1) for j in range(3,11) if (o>>j)&1):continue
        pattern[(a&b).bit_count()]+=1
    assert pattern=={3:3360,4:2520}
    raw,ps=build(G)
    cpp=Path(__file__).with_suffix('.cpp')
    with tempfile.TemporaryDirectory(prefix='p05_n32_pref_') as d:
        exe=Path(d)/'merge'
        subprocess.run(['clang++','-O3','-std=c++17',str(cpp),'-o',str(exe)],check=True)
        z=subprocess.run([str(exe),str(CAP)],input=raw,capture_output=True,text=True,check=True)
    vals=one['physical_polynomial_coefficients_zero_two_four']
    attached=rp(Q(3,8))*vals[1]%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-n32-preflight-v1',
       'bound_receipt_sha256':FILES,'prime':P,'unchanged_live_request_cap':CAP,
       'position_patterns_per_original_seed':dict(pattern),
       'independent_term_direct_axis_words_per_four_folded_seeds':
         4*sum(pattern.values())*8649*225,
       'casimir_pair_table_counts':ps,
       'preflight_input_sha256':sha256(raw.encode()).hexdigest(),
       'zero_projection_factored_prefix':z.stdout.strip().splitlines(),
       'all_attached_term_N32':attached,
       'full_switch_partial_before_N32':n22['switch_rule_partial_sum'],
       'scope':'Exact all-attached contribution plus bounded zero-projection prefix, not a full N[3,2] coefficient.',
    },indent=2))

if __name__=='__main__':main()
