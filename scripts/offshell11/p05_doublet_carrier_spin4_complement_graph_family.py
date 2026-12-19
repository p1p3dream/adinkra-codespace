"""Exact graph-radical elimination on the whole plus-sector kernel family."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind
from p05_doublet_carrier_spin4_complement_gram import kron
from p05_doublet_carrier_spin4_complement_invisible_lift import hermitian_chart,realify
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm
from sympy.polys.matrices import DomainMatrix

INVIS={0,1,18,19}
PAIRS=((18,19),(0,1))


def mf(n,m,data):return dm(array(dict(shape=(n,m),entries=data)))
def entries(M):return [[i,j,str(M.domain.to_sympy(z))] for (i,j),z in sorted(M.to_dok().items())]


def extract_graph(idx,ty,sf,F,r,mat,trace):
    sec=r['isotypes'][ty]; n=sec['adapted_size']; b=mat['blocks'][ty]
    rows=sf['rows']; cols=sorted(set(range(n))-set(rows))
    assert n==30 and len(rows)==16 and len(cols)==14
    rf={p:i for i,p in enumerate(rows)}; cf={p:i for i,p in enumerate(cols)}
    base=mf(n,n,b['base']).extract(rows,cols)
    d=base.domain;ii=d.from_sympy(s.I);zero=d.zero
    fv=F.to_dok()
    C={};V={};invis=PAIRS[idx];visible_terms=0
    for k,col,v in b['transfer']:
        i,j=divmod(k,n)
        if i not in rf or j not in cf:continue
        col=mat['selected_high_rows'][col]
        w=d.from_sympy(s.sympify(v))
        u=14*rf[i]+cf[j]
        if col<288:
            assert col//144==idx
            C[u,col%144]=w
            continue
        if col<296:continue
        a,b=divmod(col-296,20)
        assert (a in INVIS)!=(b in INVIS)
        visible_terms+=1
        iv=a if a in INVIS else b
        vis=b if a in INVIS else a
        assert iv in invis
        for l in range(6):
            val=fv.get((vis,l),zero)
            if not val:continue
            p=6*invis.index(iv)+l
            z=d(val.x,-val.y) if a in INVIS else val
            def add(k,v):
                q=V.get(k,zero)+v
                if q:V[k]=q
                elif k in V:del V[k]
            add((u,p),w*z)
            add((u,p+12),w*z*(ii if a in INVIS else -ii))
    assert visible_terms==288
    ch=DomainMatrix.from_dok(C,(224,144),d)*hermitian_chart()
    vc=DomainMatrix.from_dok(V,(224,24),d)
    full=ch.hstack(vc)
    tr=trace*hermitian_chart()
    tr=tr.hstack(zeros(16,24))
    L=sf['L'].extract([14,15],list(range(14)))
    A=kron(L,dm(eye(14)))
    ii=list(range(196))
    tail=list(range(196,224))
    top=full.extract(ii,list(range(168)))
    base0=base.extract(list(range(14)),list(range(14)))
    G=full.extract(tail,list(range(168)))-A*top
    rhs=-flatten(base.extract([14,15],list(range(14)))-L*base0)
    G=realify(G.vstack(tr));rhs=realify(rhs.vstack(zeros(16,1)))
    assert G.shape==(88,168)
    return G,rhs,top,base0,rows,cols


def affine(G,rhs):
    A,p=G.hstack(rhs).rref(method='GJ')
    if G.shape[1] in p:return None
    assert len(p)==48 and max(p)<144
    n=G.shape[1];d=G.domain
    data=A.to_dok()
    x0=DomainMatrix.from_dok({(j,0):data[i,n] for i,j in enumerate(p) if (i,n) in data},(n,1),d)
    free=sorted(set(range(n))-set(p));idx={i:j for j,i in enumerate(free)}
    ent={(j,k):d.one for k,j in enumerate(free)}
    for i,j in enumerate(p):
        for k in free:
            z=data.get((i,k))
            if z:ent[j,idx[k]]=-z
    N=DomainMatrix.from_dok(ent,(n,len(free)),d)
    assert G*x0==rhs and (G*N).is_zero_matrix
    return x0,N,p,free


def analyze(d,top,b0,N,x0):
    M=top*N
    rows=list(range(196))
    C=realify(M)
    p=list(C.rref(method='GJ')[1])
    real_size=len(p)
    select=M.extract(rows,p)
    g=flatten(b0)+top*x0
    return g,M,p,select,real_size


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    args=p.parse_args()
    r,hr=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',
              '2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5')
    mat,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    tr0,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    tr,_=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',tr0['witness_matrix_sha256'])
    sf,T,N,_=bind()
    lift=T*N
    out=[];data=[]
    for k,ty in enumerate(('1,3','3,1')):
        G,rhs,top,b0,rows,cols=extract_graph(k,ty,sf[k],lift,r,mat,
            mf(16,144,tr['blocks'][('2,4','4,2')[k]]['partial_trace_operator']))
        solved=affine(G,rhs)
        assert solved is not None
        x0,RR,p,free=solved
        z0,Z,pp,Zr,rk=analyze(sf[k],top,b0,RR,x0)
        K=[da(kf*lift)*sf[k]['Si'] for kf in sf[k]['K']]
        out.append(dict(isotype=ty,coefficient_shape=list(G.shape),graph_rank=len(p),augmented_rank=len(p),
            graph_plus_trace_consistent=True,free_real_coordinates=len(free),
            invisible_real_coordinates_free=24,effective_top_rectangle_dimension=rk,
            eliminated_chiral_coordinates=p,visible_core_equation_count=20))
        data.append(dict(isotype=ty,graph_equations=entries(G),graph_rhs=entries(rhs),
          coefficient_variables='first 144 pinned Hermitian chiral coordinates; 12 real then 12 imaginary coordinates of the 2x6 invisible TN coefficients',
          enlarged_rows=rows,remaining_columns=cols,particular_solution=entries(x0),
          null_basis=entries(RR),null_free_variable_indices=free,top_rectangle_base=entries(z0),
          top_rectangle_full_map=entries(Z),top_rectangle_basis_columns=pp,top_rectangle_reduced_map=entries(Zr),
          remaining_radical_coefficients_6_by_14_per_channel=[entries(k0) for k0 in K]))
    enc=json.dumps(dict(visible_lift=entries(lift),blocks=data),separators=(',',':'))+'\n'
    receipt=dict(schema='p05-six-graph-family-constant-cross-elimination-v1',joint_transfer_sha256=hr,
         joint_transfer_matrix_sha256=hm,graph_family_Y_sampled=False,strictly_linear_relaxation=True,
         original_rank_two_lift_condition='K = V Y^dagger; equivalently K annihilates ker(Y^dagger) when Y has full column rank',
         system_is_joint=True,disjoint_invisible_row_pairs=PAIRS,results=out,
         remaining_radical_equations='for each side and shared Y,z: Y^dagger R_0 Z=0, Y^dagger R_2 Z=0, z_perp^dagger Y^dagger R_1 Z=0 where R_a=(K_a TN)^dagger S0^-1; Z=unvec(top_rectangle_base+top_rectangle_full_map*t)',
         certificate_matrix_sha256=sha256(enc.encode()).hexdigest(),
         scope='elimination of two universal radical rows only; five other radicals and 20 core quadratics not solved; no new root or bottom test')
    with open(args.matrix,'w') as f:f.write(enc)
    with open(args.out,'w') as f:json.dump(receipt,f,indent=2);f.write('\n')


if __name__=='__main__':main()
