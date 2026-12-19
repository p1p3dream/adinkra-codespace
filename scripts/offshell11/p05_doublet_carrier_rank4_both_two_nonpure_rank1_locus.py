"""Rank-one normal locus from the literal profile and correction matrices.

Default: replay the fixed-left curve dimension bound and exact finite cut.
--emit curve or --emit full prints the characteristic-zero elimination input.
"""
import argparse
import json
import re
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn, mu
from p05_six_rank_four_tn_free_one_pure_curve import J, frames


PRIME = 1009
I_IMAGE = 469
LEFT = (1, 2, 6, 10)
Y3_CUT = 5


def code_for(chart, reduced=False):
    """Generate a straight-line Singular program, using 1-based matrix indices."""
    x, y = s.symbols('x1:4'), s.symbols('y1:4')
    xs = x + y if chart == 'full' else y
    normals = [s.Matrix((1, *x) if chart == 'full' else LEFT), s.Matrix((1, *y))]
    q = s.QQ_I.poly_ring(*xs)
    assert mu == -s.eye(2)

    def coefficient(c):
        if not reduced:
            return c
        a, b = c.as_real_imag()
        def rat(t):
            num, den = map(int, t.as_numer_denom())
            return num * pow(den, -1, PRIME)
        return (rat(a) + I_IMAGE * rat(b)) % PRIME

    def emit(e):
        return re.sub(r'\*\*(\d+)', r'^(\1)', str(e)).replace(' ', '').replace('I', 'ii')

    joint = J.applyfunc(coefficient)
    profile = [[m.applyfunc(coefficient) for m in row] for row in frames]
    names = ','.join(map(str, xs))
    code = [
        f'ring r={PRIME if reduced else "(0,ii)"},({names}),dp;',
        '' if reduced else 'minpoly=ii^2+1;',
        'short=0;option(redSB);',
    ]

    def entries(name, nr, nc, vals):
        code.append(f'matrix {name}[{nr}][{nc}]='+','.join(vals)+';')

    def matrix(name, m):
        entries(name, m.rows, m.cols, map(emit, m))

    def sub(name, source, rr, cc):
        entries(name, len(rr), len(cc), (f'{source}[{i},{j}]' for i in rr for j in cc))

    def flatten_tn(name, source):
        # Collapse two channel stacks to the literal TN-row test in H.
        entries(f'join{name}', 2, 8,
                (f'{source}[{i},{j}]' for a in (1, 2) for i in (a, a+2) for j in range(1, 5)))
        code.append(f'matrix {name}=nf(join{name}*N);')

    profiles = [DomainMatrix.from_Matrix(s.Matrix.hstack(*[
        joint[4*k:4*k+4, 4*j:4*j+4] * profile[i][j] * normals[i]
        for i in (0, 1) for j in (0, 1)
    ])).convert_to(q).to_dense() for k in (0, 1)]
    response = [s.Matrix([[q.to_sympy((-1)**j * m.extract(
        [k for k in range(4) if k != j], [1, 2, 3]).det()) for j in range(4)]])
        for m in profiles]
    for m, h in zip(profiles, response):
        hv = DomainMatrix.from_Matrix(h).convert_to(q)
        assert hv * m == DomainMatrix.from_list([[m.det(), q.zero, q.zero, q.zero]], q)
    determinants = [q.to_sympy(m.det()) for m in profiles]
    if chart != 'full':
        # No profile degree drop at the split prime; only the residual
        # numerator can acquire an extra homogenizing-coordinate factor.
        assert all(s.Poly(f, *xs).total_degree() == 2 for f in determinants)
    equations = list(map(emit, determinants))
    if chart == 'finite':
        equations.append(f'y3-{Y3_CUT}')
    code.append('ideal F='+','.join(equations)+';')
    # The reduction used for the dimension proof is raw. No residue-dependent
    # polynomial division enters the relation being homogeneous-specialized.
    code.append('qring q=std('+('ideal(0)' if reduced else 'F')+');')
    code += [
        'ideal q0=std(ideal(0));',
        'proc nf(matrix M) {int i,j;for(i=1;i<=nrows(M);i++){for(j=1;j<=ncols(M);j++){'
        'M[i,j]=reduce(M[i,j],q0);}}return(M);}',
        'proc dc(matrix M){return(reduce(det(M),q0));}',
        'proc adj4(matrix M){matrix A[4][4];int i,j,a,b,u,v;matrix C[3][3];'
        'for(i=1;i<=4;i++){for(j=1;j<=4;j++){u=0;for(a=1;a<=4;a++){if(a!=j){'
        'u++;v=0;for(b=1;b<=4;b++){if(b!=i){v++;C[u,v]=M[a,b];}}}}'
        'A[i,j]=(-1)^(i+j)*dc(C);}}return(A);}',
    ]
    matrix('J', joint)
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :])
    assert tn.rank() == 6
    matrix('N', s.Matrix.hstack(*tn.nullspace()).applyfunc(coefficient))
    for i in (0, 1):
        matrix(f'h{i}', response[i])
        matrix(f'n{i}', normals[i])
        code.append(f'poly zp{i}=-n{i}[4,1];')
    matrix('Eseed', s.diag(*response))
    code.append('matrix E=nf(Eseed*J);')
    for j in (0, 1):
        sub(f'E{j}', 'E', (1, 2), range(4*j+1, 4*j+5))
    for i in (0, 1):
        order = (1, 0) if i else (0, 1)
        for j in (0, 1):
            matrix(f'P{i}{j}', profile[i][j])
            code.append(f'matrix V{i}{j}=nf(E{j}*P{i}{j});')
        entries(f'T{i}', 4, 4, (f'V{i}{j}[{k},{l}]' for j in order for k in (1, 2) for l in range(1, 5)))
        sub(f'G{i}', f'T{i}', range(1, 5), (1, 2))
        sub(f'a{i}', f'T{i}', range(1, 5), (3,))
        z = s.zeros(2)
        z[i, 0], z[i, 1] = -normals[i][3], normals[i][2]
        matrix(f'C{i}', s.Matrix.vstack(*(z * Dlt[i][j].applyfunc(coefficient) for j in order)))
    entries('T', 4, 4, (f'G{i}[{k},{j}]' for k in range(1, 5) for i in (0, 1) for j in (1, 2)))
    code += ['poly dt=dc(T);matrix adjT=adj4(T);']
    sub('HL', 'adjT', (1, 2), range(1, 5))
    sub('HR', 'adjT', (3, 4), range(1, 5))
    code += ['matrix La=nf(HR*a0*zp1);matrix Ra=nf(HL*a1*zp0);']
    for k in (0, 1):
        other = 1-k
        hrow = [f'h{k}[1,{j}]' for j in range(1, 5)]
        entries(f'Xseed{k}', 1, 8, ['0']*4+hrow if other else hrow+['0']*4)
        code.append(f'matrix X{k}=nf(Xseed{k}*J);')
        for j in (0, 1):
            sub(f'CX{k}{j}', f'X{k}', (1,), range(4*j+1, 4*j+5))
        for i in (0, 1):
            for j in (0, 1):
                code.append(f'matrix pr{k}{i}{j}=nf(CX{k}{j}*P{i}{j}*n{i});')
        for j in (0, 1):
            sub(f'gg{k}{j}', f'G{other}', range(1, 5), (j+1,))
            code.append(f'matrix bo{k}{j}=nf(gg{k}{j}*h{k});')
            flatten_tn(f'BT{k}{j}', f'bo{k}{j}')
            vals = [f'BT{k}{j}[{a},{b}]' for a in (1, 2) for b in (1, 2)]
            vals += [('-' if other else '')+f'pr{k}{i}{l}[1,1]' if b == j else '0'
                     for i in (0, 1) for l in (0, 1) for b in (0, 1)]
            entries(f'B{k}{j}', 12, 1, vals)
    entries('B', 12, 4, (f'B{k}{j}[{i},1]' for i in range(1, 13) for k in (0, 1) for j in (0, 1)))
    # D, La, and Ra are scaled by the same dt*zp0*zp1.
    for k in (0, 1):
        code += [
            f'matrix GL{k}=nf({"" if k==0 else "-"}HL*C{k}*zp{1-k});',
            f'matrix GR{k}=nf({"" if k==1 else "-"}HR*C{k}*zp{1-k});',
            f'matrix O{k}=nf(G0*GL{k}'+(f'-dt*C{k}*zp{1-k}' if k == 0 else '')+');',
        ]
        flatten_tn(f'S{k}', f'O{k}')
        entries(f'Dseed{k}', 2, 8, (
            f'GL{k}[{i},{j}]' if j <= 4 else f'-GR{k}[{i},{j-4}]'
            for i in (1, 2) for j in range(1, 9)))
        code.append(f'matrix d{k}=nf(Dseed{k}*J);')
        for j in (0, 1):
            sub(f'd{k}{j}', f'd{k}', (1, 2), range(4*j+1, 4*j+5))
        for i in (0, 1):
            for j in (0, 1):
                code.append(f'matrix q{k}{i}{j}=nf(d{k}{j}*P{i}{j}*n{i});')
        entries(f'D{k}', 12, 1,
                [f'S{k}[{i},{j}]' for i in (1, 2) for j in (1, 2)] +
                [f'q{k}{i}{j}[{l},1]' for i in (0, 1) for j in (0, 1) for l in (1, 2)])
    entries('D', 12, 2, (f'D{j}[{i},1]' for i in range(1, 13) for j in (0, 1)))
    code += [
        # The pivot uses rows 5,6,9,10 of B, which are two copies of M
        # after permuting generators. Thus its determinant is +/- du^2.
        'matrix M[2][2]=B[5,1],B[5,3],B[9,1],B[9,3];',
        'poly du=dc(M);',
        'matrix adjM[2][2]=M[2,2],-M[1,2],-M[2,1],M[1,1];',
        'matrix V0b[2][2]=D[5,1],D[5,2],D[9,1],D[9,2];',
        'matrix V1b[2][2]=D[6,1],D[6,2],D[10,1],D[10,2];',
        'matrix A0b=nf(-adjM*V0b);matrix A1b=nf(-adjM*V1b);',
        'matrix A[4][2]=A0b[1,1],A0b[1,2],A1b[1,1],A1b[1,2],A0b[2,1],A0b[2,2],A1b[2,1],A1b[2,2];',
        'matrix R=nf(du*D+B*A);',
        'if(R[5,1]!=0 or R[5,2]!=0 or R[6,1]!=0 or R[6,2]!=0'
        ' or R[9,1]!=0 or R[9,2]!=0 or R[10,1]!=0 or R[10,2]!=0){'
        'print("bad pivot residual");quit;}',

        'poly px=-R[1,1];poly py=R[1,2];',
    ]
    if reduced:
        # Row 2 of the projected solve. This single congruence already
        # bounds the dimension of all stronger localized systems.
        code += [
            'poly row2=R[2,1]*py+R[2,2]*px;setring r;',
            'ideal equation=F,imap(q,row2);',
            f'ring projective={PRIME},(y1,y2,y3,y0),dp;',
            'ideal p0=homog(imap(r,F),y0);ideal p1=homog(imap(r,equation),y0);',
            'ideal pinf=p0,y0;',
            'print(dim(std(p0)));print(dim(std(pinf)));print(dim(std(p1)));quit;',
        ]
        return '\n'.join(code)+'\n'
    code += [
        'matrix uv[2][1]=py,px;',
        'matrix rr=nf(R*uv);matrix uc=nf(A*uv);',
        'matrix kc[4][1]=px*La[1,1],px*La[2,1],py*Ra[1,1],py*Ra[2,1];kc=nf(kc);',
        'ideal rankeq;int v;for(v=1;v<=12;v++){rankeq[v]=rr[v,1];}',
        'ideal ampeq;int w;for(w=2;w<=4;w++){'
        'ampeq[w-1]=reduce(kc[1,1]*uc[w,1]-uc[1,1]*kc[w,1],q0);}',
        'ideal fac=h0[1,1],h1[1,1],zp0,zp1,dt,du,px,py,kc[1,1],uc[1,1];',
        'print(size(rankeq));print(size(ampeq));',
        'setring r;ideal total=F,imap(q,rankeq),imap(q,ampeq);ideal ff=imap(q,fac);',
        'LIB "elim.lib";',
        'int k;list L;ideal g=std(total);',
    ]
    if chart == 'finite':
        code += [
            'ideal base=std(F);print(vdim(base));',
            'for(k=1;k<=size(ff);k++){L=sat(base,ideal(ff[k]));base=std(L[1]);}',
            'print(vdim(base));',
            'matrix certificate=lift(total,ideal(1));matrix check=matrix(total)*certificate;',
            'print(check[1,1]==1);',
        ]
    code += [
        'for(k=1;k<=size(ff);k++){L=sat(g,ideal(ff[k]));g=std(L[1]);}',
        'print(dim(g));print(g[1]==1);quit;',
    ]
    return '\n'.join(code)+'\n'


def run(code):
    p = subprocess.run(['Singular', '-q'], input=code, text=True, capture_output=True, check=True)
    assert not p.stderr.strip(), p.stderr
    return list(map(int, p.stdout.split()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--emit', choices=('finite', 'curve', 'full'))
    args = parser.parse_args()
    if args.emit:
        print(code_for(args.emit), end='')
        return
    assert s.isprime(PRIME) and I_IMAGE**2 % PRIME == PRIME-1
    projective = run(code_for('curve', reduced=True))
    finite = run(code_for('finite'))
    assert projective == [2, 1, 1], projective
    assert finite == [7, 3, 4, 4, 1, -1, 1], finite
    print(json.dumps(dict(
        fixed_left_normal=LEFT,
        right_normal_chart=['1', 'y1', 'y2', 'y3'],
        pivot_rows_one_based=[5, 6, 9, 10],
        ratio_residual_row_one_based=1,
        amplitude_coordinate_one_based=1,
        projected_residual_count=7,
        amplitude_residual_count=3,
        projective_dimension_bound=dict(
            split_prime=PRIME, i_image=I_IMAGE, cone_dimensions=projective,
            characteristic_zero_rank_one_chart_dimension_at_most=0,
        ),
        finite_cut=dict(y3=Y3_CUT, profile_length=4, localized_profile_length=4,
                        exact_lift_identity=True, saturated_unit_ideal=True),
        scope='Specified rank-one pivot on the fixed-left slice only. Full normal chart and other rank strata not closed.',
    ), indent=2))


if __name__ == '__main__':
    main()
