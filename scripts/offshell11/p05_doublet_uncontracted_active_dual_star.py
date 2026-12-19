"""Exact signature and Witt-space budget from the fixed charge-0 star."""
from hashlib import sha256
import json
from math import lcm

from p05_doublet_uncontracted_active_dual_invariant import bind_state
from p05_doublet_uncontracted_euler_first_bracket import adj, root
from p05_doublet_gauge_spin32 import Z
from p05_six_silent_one_form_exact import dm


def inertia(A):
    """Integer Hermitian Bareiss congruence with exact division and pivot signs."""
    M=A.to_Matrix()
    assert M==adj(M)
    n=M.rows
    parts={}
    den=1
    for ij,v in M.todok().items():
        r,i=v.as_real_imag()
        a,b=r.as_numer_denom();c,d=i.as_numer_denom()
        parts[ij]=(int(a),int(b),int(c),int(d))
        den=lcm(den,int(b),int(d))
    R=[[0]*n for _ in range(n)]
    J=[[0]*n for _ in range(n)]
    for (u,v),(a,b,c,d) in parts.items():
        R[u][v]=a*(den//b);J[u][v]=c*(den//d)
    pos=neg=0
    last=1
    h=sha256(); history=[]
    for k in range(n):
        ds=[i for i in range(k,n) if R[i][i]]
        if not ds:
            z=next(((i,j) for i in range(k,n) for j in range(i+1,n) if R[i][j] or J[i][j]),None)
            if z is None:
                assert all(not R[i][j] and not J[i][j] for i in range(k,n) for j in range(k,n))
                break
            i,j=z
            # Replace e_i by e_i+u e_j. u=1 or i gives a nonzero real diagonal.
            phase=1 if R[i][j] else 2
            r0,im0=R[i][j],J[i][j]
            for a in range(k,n):
                if a==i:continue
                r,b=R[j][a],J[j][a]
                if phase==2:r,b=b,-r
                R[i][a]+=r;J[i][a]+=b
                R[a][i]=R[i][a];J[a][i]=-J[i][a]
            R[i][i]=2*r0 if phase==1 else -2*im0
            history.append(['shear',i,j,phase])
            ds=[i]
        w=min(ds,key=lambda i:(abs(R[i][i]),i))
        if w!=k:
            for M0 in (R,J):
                M0[k],M0[w]=M0[w],M0[k]
                for rr in M0:rr[k],rr[w]=rr[w],rr[k]
            history.append(['swap',k,w])
        p=R[k][k];assert p and not J[k][k]
        if (p>0)==(last>0):pos+=1
        else:neg+=1
        for z in (p,last):
            nbytes=max(1,(abs(z).bit_length()+7)//8)
            h.update(bytes([int(z<0)]));h.update(nbytes.to_bytes(4,'big'))
            h.update(abs(z).to_bytes(nbytes,'big'))
        for i in range(k+1,n):
            a,b=R[i][k],J[i][k]
            ri,ji=R[i],J[i]
            for j in range(i,n):
                c,d=R[j][k],J[j][k]
                x,u=divmod(p*ri[j]-(a*c+b*d),last)
                y,v=divmod(p*ji[j]-(b*c-a*d),last)
                assert not u and not v
                ri[j]=R[j][i]=x
                ji[j]=y;J[j][i]=-y
        last=p
    return dict(inertia=[pos,neg,n-pos-neg],integer_scale=str(den),
                pivot_chain_sha256=h.hexdigest(),shears=sum(x[0]=='shear' for x in history))


def main():
    X,Y,C,G,h,g=bind_state()
    M=Y[0,1].hstack(*(Y[0,i] for i in range(2,8)))
    rows=G.shape[0]
    _,pc=M.rref(method='GJ');rank=len(pc)
    J=M.extract(range(rows),pc)
    # The saddle congruence has Schur complement -J^dagger G^{-1} J.
    # This avoids clearing the enormous denominators of the explicit inverse.
    saddle=G.hstack(J).vstack(dm(adj(J.to_Matrix())).hstack(dm(Z(rank,rank))))
    gin,sin=inertia(G),inertia(saddle)
    n,m,z=gin['inertia']; sp,sm,sz=sin['inertia']
    a,b=sm-m,sp-n;c=224-a-b
    assert sz==rank-a-b
    assert [n,m,z]==[134,144,0] and [a,b,c]==[70,92,62]
    r,s0=n-a,m-b
    print(json.dumps(dict(schema='p05-six-active-dual-fixed-star-inertia-v1',
        common_gram_sha256=g,saved_return_sha256=h,fixed_host_charge=0,
        G_certificate=gin,compressed_saddle_certificate=sin,star_gram_inertia=[a,b,c],star_Y_rank=rank,
        star_coordinates=224,forced_nondegenerate_star_rank=a+b,
        residual_ambient_inertia=[r,s0],residual_ambient_dimension=r+s0,
        upper_bound_on_full_star_vector_rank=a+b+min(r,s0),
        minimum_star_linear_relations=224-a-b-min(r,s0),
        remaining_schur_coordinates=896-a-b,nonstar_coordinates=672,star_radical_coordinates=c,
        remaining_problem='rank- and inertia-constrained Schur completion including the residual star radical',
        scope='new necessary conditions on actual U at fixed C and G; no full factorization or class exclusion'),indent=2))


if __name__=='__main__':main()
