"""Check fixed diagonal defect row containment over Q(i), at pure time only."""
import p05_doublet_dirac_quadratic_ward as q


def main():
    D=q.Data()
    _,a,G=q.bind(D)
    E,_=q.reciprocal(D,a,G)
    gb,gf,_=D.gauge_coefficients()
    rb,_=q.Fiber.time_section(D.B,gb[0],D.b0); rf,_=q.Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,q.piv(rb)]; F=rf[:,q.piv(rf)]
    lf=q.Lift(F); lb=q.Lift(B)
    fs=[lf.coordinates(rf*x[0]*B) for x in D.fb]
    bs=[lb.coordinates(rb*x*F) for x in D.bf]
    K=q.row_conditions([f.col_join(e*B) for f,e in zip(fs,E)])
    N,_=q.exact_kernel(K)
    for i,(f,b) in enumerate(zip(fs,bs)):
        S=N[112*i:112*i+80,:].T
        R=4*q.eye(80)-f*b
        rank=lambda x:len(q.dm(x).rref(method='GJ')[1])
        row=(i,rank(S),rank(R),rank(S.col_join(R)))
        assert row[1:] == (62,36,62), row
        print(row,flush=True)


if __name__ == '__main__':
    main()
