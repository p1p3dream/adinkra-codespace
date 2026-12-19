"""Decide the two reciprocal products on a fixed projected kernel, over a complex closure."""
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix


def classify(W):
    """W: exact characteristic-zero field matrix; rows span (sL,tL,sR,tR) in that order.

    The result is for this particular kernel (or over the algebraic closure of
    its coefficient field), not automatically for every parameter specialization.
    """
    K = W.domain
    if W.shape[1] != 4 or not K.is_Field or not K.is_Exact or K.characteristic() != 0:
        raise ValueError('expected four columns over an exact characteristic-zero field')
    rows = W.to_list()
    a,b,c,d = [[row[j] for row in rows] for j in range(4)]
    def prod(x,y):
        return [x[i]*y[j] if i==j else x[i]*y[j]+x[j]*y[i]
                for i,j in combinations_with_replacement(range(len(rows)), 2)]
    def nz(x): return any(t != K.zero for t in x)
    def proportional(x,y):
        j=next(i for i,t in enumerate(y) if t!=K.zero)
        return all(p*y[j]==q*x[j] for p,q in zip(x,y))
    if not rows or not all(nz(x) for x in (a,b,c,d)):
        return False,'zero scale coordinate'
    ab=prod(a,b); cd=prod(c,d)
    q=[x-y for x,y in zip(ab,cd)]
    if not nz(q):
        return True,'products agree identically'
    for name,y in [('sL^2',prod(a,a)),('sL*tL',ab),('tL^2',prod(b,b))]:
        if proportional(q,y):
            return False,'difference proportional to '+name
    return True,'quadric has a point with nonzero common product'


def from_join(M):
    """Columns of M: shift variables first, then sL,tL,sR,tR. All RHS zero."""
    if M.shape[1]<4:
        raise ValueError("missing scale columns")
    n=M.shape[1]
    ker=M.nullspace()  # DomainMatrix stores the kernel basis as rows.
    W=ker.extract(range(ker.shape[0]),range(n-4,n)).rowspace()
    return classify(W)


if __name__=='__main__':
    import sympy as s
    def field(m):return DomainMatrix.from_Matrix(m).convert_to(s.QQ)
    examples=[
        (s.zeros(0,4),False),
        (s.Matrix([[1,0,1,1]]),False),
        (s.Matrix([[2,1,1,2]]),True),
        (s.Matrix([[2,1,1,1]]),False),
        (s.Matrix([[1,0,1,-1],[0,1,0,1]]),False), # difference = sL^2
        (s.Matrix([[1,0,1,0],[0,1,-1,1]]),False), # difference = tL^2
        (s.Matrix([[1,0,1,0],[0,1,0,2]]),False),  # difference = -sL*tL
        (s.Matrix([[1,1,0,0],[0,0,1,-1]]),True),  # requires nonreal coordinates
        (s.eye(4),True),
    ]
    for m,expected in examples:
        assert classify(field(m))[0] == expected
        # Independently test normalized existence via the ideal of the two products.
        if m.rows:
            x=s.symbols('x:'+str(m.rows))
            a,b,c,d=s.Matrix([x])*m
            ideal=s.groebner([a*b-1,c*d-1],*x,domain=s.QQ)
            assert (list(ideal)!=[1])==expected
        # Add a shift which is linearly linked to sL. Projection must recover row(m).
        n=s.Matrix.hstack(*m.nullspace()).T if m.nullspace() else s.zeros(0,4)
        joined=s.zeros(n.rows,1).row_join(n).col_join(s.Matrix([[1,-1,0,0,0]]))
        assert from_join(field(joined))[0] == expected
    print('9 fixed-kernel checks passed, including a complex-only witness and all three obstructing forms')
