"""Check sufficiency of four vectors and two forms for the untilted boson wave equations."""
import json
from sympy import I, Matrix, diag, eye, zeros
from p05_six_mixed_duality_equations import wedge, star

def test(p,screen=None):
    d0,d1,d2,d3=[wedge(p,j) for j in range(4)]
    M=d3*star*d1
    def block(sign):
        return diag(M,(sign*I*star*d1).row_join(d2))
    D=diag(block(1),block(-1))
    G=diag(d0,d0,d1,d0,d0,d1)
    assert D*G==zeros(D.rows,G.cols) and G.rank()==12
    dim=40-D.rank()-G.rank()
    out=dict(p=list(map(int,p)),gauge_rank=G.rank(),equation_rank=D.rank(),wave_dimension=dim)
    if screen is None:
        assert dim==0
        return out
    S=Matrix.hstack(*screen); T=Matrix.hstack(*(wedge(screen[(j+1)%3],1)*screen[(j+2)%3] for j in range(3)))
    W=diag(diag(S,(I*S).col_join(T)),diag(S,(-I*S).col_join(T)))
    assert dim==12 and D*W==zeros(D.rows,12) and G.row_join(W).rank()==24
    vc=diag(d1,d1,zeros(0,10),d1,d1,zeros(0,10))
    tc=diag(zeros(0,10),d2,zeros(0,10),d2)
    assert (vc*W).rank()==12 and (tc*W).rank()==6
    assert (diag(block(-1),block(1))*W).rank()==6
    out.update(vector_curl_rank=12,tensor_curl_rank=6,opposite_sign_residual_rank=6)
    return out

def main():
    u=[eye(5)[:,i] for i in range(5)]
    print(json.dumps(dict(schema='p05-six-potential-untilted-boson-equations-v1',cases=[
        test(u[0]),test(u[1]),test(u[0]+u[1],u[2:5]),
        test(5*(u[0]+u[2]),[-u[1],u[3],u[4]])]),indent=2))
if __name__=='__main__':main()
