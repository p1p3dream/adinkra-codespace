"""Exact one-source application of a self-adjoint positive Gram, without a matrix.

supply apply(v)=D P D* v in the actual quotient, on rational coordinates.
The inner product need not be the coordinate dot product. A kernel_vector is
a dual via the same positive inner product used to implement the adjoint.
"""
from fractions import Fraction as Q


def source_test(apply, source):
    r = tuple(map(Q, source))
    n = len(r)
    if not any(r):
        return {"status": "image", "potential": r, "relation": (Q(1),)}
    pivot = {}
    powers = [r]
    for j in range(n + 1):
        v = list(powers[j])
        c = [Q(0)] * (n+1)
        c[j] = Q(1)
        for i in sorted(pivot):
            b, h = pivot[i]
            s = v[i]
            if s:
                v = [x-s*y for x,y in zip(v,b)]
                c = [x-s*y for x,y in zip(c,h)]
        i = next((k for k,x in enumerate(v) if x), None)
        if i is None:
            # c is monic at j and is the first relation on this source.
            u = tuple(sum(c[k]*powers[k-1][l] for k in range(1,j+1)) for l in range(n))
            c = tuple(c[:j+1])
            if c[0]:
                u = tuple(-x/c[0] for x in u)
                assert tuple(apply(u)) == r
                return {"status":"image", "potential":u, "relation":c}
            assert any(u) and tuple(apply(u)) == (Q(0),)*n
            return {"status":"kernel_component", "kernel_vector":u, "relation":c}
        s = v[i]
        pivot[i] = ([x/s for x in v], [x/s for x in c])
        if j < n:
            w = tuple(map(Q,apply(powers[j])))
            if len(w) != n:
                raise ValueError("Gram action changed target dimension")
            powers.append(w)
    raise AssertionError("missing dependence")


if __name__ == "__main__":
    # Independent small exact examples; these do not instantiate the metric map.
    G = lambda x: (x[0]+x[1],x[0]+x[1],3*x[2])
    for r in [(0,0,0),(1,1,0),(1,1,2)]:
        out = source_test(G,r)
        assert out["status"] == "image" and G(out["potential"]) == r
    for r in [(1,-1,0),(2,1,4)]:
        out = source_test(G,r)
        z = out["kernel_vector"]
        assert sum(x*y for x,y in zip(z,r)) and G(z) == (0,0,0)
    print("5 exact controls pass; physical Gram not supplied")
