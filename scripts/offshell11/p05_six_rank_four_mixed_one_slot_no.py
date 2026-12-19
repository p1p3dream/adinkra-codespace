"""Test the compact graph/kernel/single-slot parameter space on every residue chart."""
from itertools import product
import json
import subprocess

import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
from p05_six_rank_four_mixed_both_full_slots import main as atlas


def test_side(i, side, _roots, graph, amplitudes, _M, T, S, E, vals, F, G):
    a,b,c = fibre = s.symbols('a b c')
    coords = (*fibre,*amplitudes,*graph)
    tn, th = read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json')
    A,B = (mf(6,4,m).to_Matrix() for m in tn['cases'][i]['outer_maps'])
    nt = s.Matrix.hstack(*A.row_join(B).nullspace())
    assert nt.shape == (8,2)
    k = s.Matrix([amplitudes])*E
    vcoeff = s.Matrix([fibre])
    prime, ii = 1009, 469
    assert s.isprime(prime) and (ii**2+1)%prime==0

    def export(name, Z):
        def coeff(z):
            re,im = z.as_real_imag()
            # Reject any denominator nonunit at the chosen place.
            return sum(mult*int(t.p)*pow(int(t.q),-1,prime) for mult,t in ((1,re),(ii,im)))%prime
        def poly(z):
            return '+'.join('*'.join([str(coeff(d))]+[str(v)+'^'+str(n) for v,n in zip(coords,m) if n])
                            for m,d in s.Poly(z,*coords,domain=s.QQ_I).terms())
        return f'matrix {name}[{Z.rows}][{Z.cols}]='+','.join(poly(w) for w in Z)+';'

    for j in (0,1):
        v = vcoeff*S[j]
        h = v*F
        D = vals[0].col_join(vals[1]).col_join(vcoeff*T[j])
        C = h.col_join(k*G).col_join(v*G)
        L = (h*nt[:4,:]).col_join(h*nt[4:,:])
        code = [f'ring R={prime},('+','.join(map(str,coords))+'),dp;',
                export('D',D),export('C',C),export('L',L),'ideal I=minor(D,3),minor(C,3),det(L);']
        expected = []
        for n,indices in enumerate(product(range(2),range(2),range(3))):
            chart = []
            for vs,m in zip((graph,amplitudes,fibre),indices):
                chart += list(vs[:m])+[vs[m]-1]
            code += [f'ideal P{n}=std(I+ideal('+','.join(map(str,chart))+'));',
                     f'print(P{n}); print("end{n}");']
            expected.extend(['1',f'end{n}'])
        out = subprocess.run(['Singular','-q'],input='\n'.join(code+['quit;']),text=True,capture_output=True,check=True)
        assert not out.stderr.strip() and out.stdout.splitlines()==expected, (out.stdout,out.stderr)
        yield dict(rank_two_original_side=side, supported_channel=2*j, tn_receipt=th,
                   chart_order='first nonzero coordinate, graph then kernel then slot',unit_charts=list(range(12)))


if __name__=='__main__':
    cases=atlas(test_side)
    assert len(cases)==4
    print(json.dumps(dict(prime=1009,i_image=469,cases=cases,
                          scope='fixed c=0 full visible rank four, mixed original graph ranks, one full physical slot'),
                     indent=2))
