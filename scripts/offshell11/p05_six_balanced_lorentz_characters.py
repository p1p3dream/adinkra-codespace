"""External tensor-character lifts; no identification of boost matrices on W."""
from collections import Counter
from p05_six_gravitino_aux_floor import one, v, twoform, mult, dim


def branch(a,b):
    # Spin(5) tensor highest weight (a,b), interlaced Spin(4) weights (m,n).
    return Counter((m+n+1,m-n+1) for m in range(b,a+1) for n in range(-b,b+1))


def main():
    w = mult(40,one)+mult(14,twoform)+mult(34,v)+mult(2,Counter({(3,3):1}))
    for c in range(3):
        complement=(mult(21-9*c,one)+mult(9+3*c,twoform)+mult(19,v)
                    +Counter({(3,3):7-c,(2,4):4,(4,2):4}))
        target=w+complement
        amounts=[31-6*c,25-2*c,19+3*c,5-c,4]
        out=Counter()
        for n,(a,b) in zip(amounts,[(0,0),(1,0),(1,1),(2,0),(2,1)]):
            out+=mult(n,branch(a,b))
        assert out==target and dim(out)==556
        print(f'c={c}:', amounts)


if __name__=='__main__':
    main()
