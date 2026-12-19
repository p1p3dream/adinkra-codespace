"""A finite projective determinant bound for the joined-rank-four diagonal."""
import hashlib
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_doublet_carrier_rank4_both_two_nonpure_rankdrop import (
    P, II, X, R, J, frames, read, reduce, dm, emit, adj,
)


def program():
    normals = [s.Matrix(X), AUTO*s.Matrix(X)]
    pf = [[m.applyfunc(reduce) for m in row] for row in frames]
    join = J.applyfunc(reduce)
    profiles = [dm(s.Matrix.hstack(*[
        join[4*k:4*k+4, 4*j:4*j+4]*pf[i][j]*normals[i]
        for i in (0, 1) for j in (0, 1)
    ])) for k in (0, 1)]
    h = [s.Matrix([[R.to_sympy(v) for v in adj(m).to_list()[0]]]) for m in profiles]
    nc = [[m.applyfunc(reduce) for m in row] for row in Dlt]
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :]).applyfunc(reduce)
    nk = DomainMatrix.from_Matrix(tn).convert_to(s.GF(P)).nullspace().to_Matrix().T % P
    _, pc = DomainMatrix.from_Matrix(nk.T).convert_to(s.GF(P)).rref()
    nk = nk*nk[list(pc), :].inv_mod(P) % P
    assert nk.shape == (8, 2) and ((tn*nk) % P).is_zero_matrix
    code = [f'ring r={P},({",".join(map(str, X))}),dp;short=0;option(redSB);',
            'ideal F='+','.join(emit(m.det()) for m in profiles)+';qring Q=std(F);']

    def entries(name, rows, cols, values):
        code.append(f'matrix {name}[{rows}][{cols}]='+','.join(map(str, values))+';')

    def mtx(name, m):
        entries(name, m.rows, m.cols, (str(v).replace('**', '^').replace(' ', '') for v in m))

    def sub(name, m, rows, cols):
        entries(name, len(rows), len(cols), (f'{m}[{i},{j}]' for i in rows for j in cols))

    for i, x in enumerate(h):
        mtx(f'h{i}', x)
    mtx('Eseed', s.diag(*h))
    mtx('J', join)
    mtx('N', nk)
    mtx('I', s.eye(4))
    code.append('matrix E=Eseed*J;')
    for j in (0, 1):
        sub(f'E{j}', 'E', (1, 2), range(1+4*j, 5+4*j))
    for i in (0, 1):
        for j in (0, 1):
            mtx(f'P{i}{j}', pf[i][j])
            code.append(f'matrix V{i}{j}=E{j}*P{i}{j};')
        order = (1, 0) if i else (0, 1)
        entries(f'R{i}', 4, 4, (f'V{i}{j}[{k},{l}]' for j in order
                                for k in (1, 2) for l in range(1, 5)))
        sub(f'G{i}', f'R{i}', range(1, 5), (1, 2))
        sub(f'a{i}', f'R{i}', range(1, 5), (3,))
        code.append(f'matrix A{i}=a{i}*h{i};')
        z = s.zeros(2, 2)
        z[i, :] = s.Matrix([[-normals[i][3], normals[i][2]]])
        mtx(f'C{i}', s.Matrix.vstack(*[z*nc[i][j] for j in order]))
    entries('T', 4, 4, (f'G{i}[{k},{j}]' for k in range(1, 5) for i in (0, 1) for j in (1, 2)))
    code.append('poly d=det(T);')
    for i in (1, 2):
        for j in (1, 2, 3, 4):
            sub(f'Cof{i}{j}', 'T', [k for k in range(1, 5) if k != j],
                [k for k in range(1, 5) if k != i])
    entries('U', 2, 4, (f'{(-1)**(i+j)}*det(Cof{i}{j})' for i in (1, 2) for j in range(1, 5)))
    code.append('matrix Q0=G0*U; matrix Q1=d*I-Q0;')
    for k, (q0, y) in enumerate([('Q1', 'A0'), ('Q1', '-C0'), ('Q0', 'A1'), ('Q0', '-C1')]):
        code.append(f'matrix O{k}={q0}*({y});')
        o = f'O{k}'
        entries(f'OJ{k}', 2, 8, (f'{o}[{i},{j}]' for a in (1, 2) for i in (a, a+2) for j in range(1, 5)))
        code.append(f'matrix K{k}=OJ{k}*N;')
    entries('S', 4, 4, (f'K{k}[{i},{j}]' for i in (1, 2) for j in (1, 2) for k in range(4)))
    code += [
        'ideal qb=std(ideal(0)); int i,j;',
        'for(i=1;i<=4;i++){for(j=1;j<=4;j++){S[i,j]=reduce(S[i,j],qb);}}',
    ]
    return '\n'.join(code)+'\n'


CHECK = """
poly delta=reduce(det(S),qb);print(deg(delta));print(size(delta));
ring base_projective=1009,(x0,x1,x2,x3),dp;short=0;
ideal F0=imap(r,F);poly D0=imap(Q,delta);
ideal B=F0,D0;B=std(B);print(dim(B));
ideal Bi=B,x3+x0+3*x1+5*x2;print(dim(std(Bi)));
ideal Ba=subst(B,x3,1-x0-3*x1-5*x2);
ring base_affine=1009,(x0,x1,x2),dp;short=0;
ideal Ba=imap(base_projective,Ba);ideal g=std(Ba);print(vdim(g));quit;
"""


def main():
    _, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_rank3_cut-20261202.json',
                 '11a0323e6a583b94807f70415e06e543f019ad370fc332d6eddc1af3dd821cf6')
    assert s.isprime(P) and II**2 % P == P-1 and AUTO.det() % P
    src = program()
    out = subprocess.run(['Singular', '-q'], input=src+CHECK, text=True,
                         capture_output=True, check=True)
    assert not out.stderr.strip() and out.stdout.splitlines() == ['62', '943', '1', '0', '992'], out
    print(json.dumps(dict(
        input=sh, prime=P, i_image=II, literal_singular_program_sha256=hashlib.sha256(src.encode()).hexdigest(),
        determinant_degree=62, residual_determinant_terms=943, residual_affine_cone_dimension=1,
        affine_normalization='x3+x0+3*x1+5*x2=1', residual_infinity_cone_dimension=0,
        residual_projective_scheme_length=992,
        scope='Necessary determinant scheme, retaining artificial pivot zeros and multiplicities. No reciprocity decision.',
    ), indent=2))


if __name__ == '__main__':
    main()
