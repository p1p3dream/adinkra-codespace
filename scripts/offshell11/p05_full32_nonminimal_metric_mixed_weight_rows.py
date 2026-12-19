#!/usr/bin/env python3
"""Bind the actual compact-torus PBW words for the scoped mixed metric test."""
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json

import p05_full32_cartan_offline_spin_overlap as O


def main():
    p=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
    loc=p/'p05_full32_nonminimal_metric_pure_degree5_annihilator-20261203.json'
    sha=sha256(loc.read_bytes()).hexdigest()
    assert sha=='ca274e6c3ecf27add7fb421d7dd13a70b3f8ed3dd1e935be2929fce98e2acf08'
    g=O.table(1)
    def unit(i,j):
        return O.add((O.F(1,2),g[(i,)]),(O.F(1,2),g[(j,)]))
    k=g[(1,)]
    ell=O.scale(g[(6,)],O.F(1,2))
    e=unit(2,7)
    f,h=unit(3,8),unit(4,9)
    fp,hp=unit(5,10),O.scale(g[(0,)],O.F(1,2))
    vectors=(e,f,h,fp,hp)
    for x in vectors:
        assert O.mul(x,x)==O.I and not O.anti(x,k) and not O.anti(x,ell)
    for x,y in combinations(vectors,2):
        assert not O.anti(x,y)
    n=O.scale(O.mul(e,k),O.F(1,2))
    H1,H2=O.mul(f,h),O.mul(fp,hp)  # multiply by i for compact eigenvalues
    assert O.mul(H1,H1)==O.scale(O.I,-1)
    assert O.mul(H2,H2)==O.scale(O.I,-1)
    assert not O.comm(H1,H2) and not O.comm(H1,n) and not O.comm(H2,n)
    C={(i,31-i):O.F(O.cl.gram.C[i]) for i in range(32)}
    B=O.mul(C,k)
    for H in (H1,H2):
        assert not O.add((1,O.mul(O.trans(H),B)),(1,O.mul(B,H)))
        assert not O.add((1,O.mul(O.trans(H),C)),(1,O.mul(C,H)))

    def gaussian_columns(s,t,half,both=True):
        re=O.add((1,O.I),(-s*t,O.mul(H1,H2))) if both else O.I
        im=O.add((s,H1),(t,H2)) if both else O.scale(H1,s)
        out=[]
        used=set()
        for j in range(16*half,16*(half+1)):
            col=[(i,int(re.get((i,j),0)),int(im.get((i,j),0))) for i in range(32)
                 if re.get((i,j),0) or im.get((i,j),0)]
            supp={i for i,_,_ in col}
            if supp&used:
                assert supp <= used
                continue
            assert all(i//16==half for i in supp)
            for H,sgn in ([(H1,s),(H2,t)] if both else [(H1,s)]):
                r={(i,0):a for i,a,b in col if a}
                u={(i,0):b for i,a,b in col if b}
                assert O.mul(H,r)==O.scale(u,sgn)
                assert O.mul(H,u)==O.scale(r,-sgn)
            out.append(col)
            used.update(supp)
        assert len(out)==(4 if both else 8)
        return out

    act=gaussian_columns(1,1,1)+gaussian_columns(1,-1,1)
    rad=gaussian_columns(1,1,0)+gaussian_columns(1,-1,0)[:1]
    assert len(act)==8 and len(rad)==5
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-mixed-weight-rows-v1',
        'pure_degree5_receipt_sha256':sha,
        'torus':'H1=i (Gamma3+Gamma8)(Gamma4+Gamma9)/4; H2=i (Gamma5+Gamma10) Gamma0/4',
        'active_eight_plus_basis_gaussian':act,
        'radical_five_basis_gaussian':rad,
        'seven_active_word_omits_index':7,
        'seven_active_spectator_dual_radical_index':4,
        'weight_bounds_doubled':{
            'eight_active_word_H1':13,
            'seven_active_word_H1_H2':[12,4],
            'raw_theta_rad_zero_H1_max':11,
            'at_H1_max_raw_H2_max':3,
            'seven_word_selected_spectator_output_H1_H2':[11,5]},
        'literal_charge_rows_ax':'zero raw, with actual gauge preimage zero',
        'scope':'Eight-active relation all spectators; one seven-active relation for its selected dual spectator. Same one-rotation cubic correction.',
    },indent=2))


if __name__=='__main__':
    main()
