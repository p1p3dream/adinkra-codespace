"""Dual Gram certificate on the last full-visible TN four-plane family."""
from itertools import combinations_with_replacement
import json
import numpy as np
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

PRIME=65537
I_MOD_P=256


def reduce_coefficient(z):
    def rational(x):
        n,d=map(int,x.as_numer_denom())
        return n*pow(d,-1,PRIME)%PRIME
    a,b=z.as_real_imag()
    return (rational(a)+I_MOD_P*rational(b))%PRIME


def products(forms):
    # Rows indexed by (dual form, multiplier left index, multiplier right index).
    # Columns indexed by the two lexicographic degree-two monomials.
    pairs=list(combinations_with_replacement(range(4),2))
    n=len(pairs)
    idx={(i,j):pairs.index(tuple(sorted((i,j)))) for i in range(4) for j in range(4)}
    M=np.zeros((len(forms)*16,n*n),dtype=np.int64)
    for k,h in enumerate(forms):
        for a in range(4):
            for b in range(4):
                for i in range(4):
                    for j in range(4):
                        M[16*k+4*a+b,n*idx[a,i]+idx[b,j]]=h[i,j]
    return M


def minor(M):
    M=M.copy()
    n,m=M.shape
    ids=list(range(n)); value=1
    for j in range(m):
        hits=np.flatnonzero(M[j:,j])
        assert len(hits), ('missing pivot',j)
        k=j+int(hits[0])
        if k!=j:
            M[[j,k]]=M[[k,j]]; ids[j],ids[k]=ids[k],ids[j]
            if n==m: value=-value
        lead=int(M[j,j]); value=value*lead%PRIME
        M[j]=M[j]*pow(lead,-1,PRIME)%PRIME
        M[j+1:]=(M[j+1:]-M[j+1:,j,None]*M[j])%PRIME
    return ids[:m],value%PRIME


def main():
    assert s.isprime(PRIME) and I_MOD_P**2%PRIME==PRIME-1
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    _,ah=read('six-rank-four-tn-probe-atlas-20261202.json',
              '400b57f2fd0de1a925d27e1add136810051fa2a8594070ed4826df04d5550049')
    sf,T,N,refs=bind(); F=T*N; out=[]
    for side,d in zip(sf,z['cases']):
        A,B=[mf(6,4,x) for x in d['outer_maps']]
        P=A.vstack(B).transpose().nullspace(divide_last=True)
        assert P.shape==(8,12) and (P*A.vstack(B)).is_zero_matrix
        U,V=P[:,:6],P[:,6:]
        D=[U*A,U*B,V*A]
        assert V*B==-D[0]
        k=[a*F for a in side['K']]; S=side['Si']
        middle=(da(k[1])*S*k[1]).scalarmul(s.Rational(1,2))
        off=-da(k[0])*S*k[2]
        G=(middle-da(k[0])*S*k[0]).hstack(off).vstack(
            da(off).hstack(middle-da(k[2])*S*k[2]))
        H=P*G*da(P); assert H.shape==(8,8) and H==da(H)
        J=H.inv()
        forms=[np.array((da(a)*J*b).to_Matrix().applyfunc(reduce_coefficient).tolist(),dtype=np.int64)
               for a in D for b in D]
        M=products(forms); assert M.shape==(144,100)
        ids,_=minor(M); _,det=minor(M[ids,:]); assert det
        out.append(dict(side=d['isotype'],reference_gram_rank=8,product_rank=100,
                        pivot_rows=ids,determinant_mod_prime=det))
    print(json.dumps(dict(inputs=[zh,ah],baseline=refs,prime=PRIME,i_mod_prime=I_MOD_P,
                          cases=out),indent=2))


if __name__=='__main__': main()
