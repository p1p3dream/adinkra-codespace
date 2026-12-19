"""Whole ordinary input test at pure time for the fixed dilatino/gaugino and geometric rows."""
import json
from hashlib import sha256
from sympy import SparseMatrix
from p05_doublet_dilatino_vector_candidate import bind
from p05_doublet_gauge_spin32 import Data,Fiber,Lift,ROOT,eye,Z,join,rank,zero
from p05_six_silent_one_form_exact import piv,evaluate_arrows

def main():
    D=Data(); gb,gf,_=D.gauge_coefficients();_,a,_=bind(D)
    rb,_=Fiber.time_section(D.B,gb[0],D.b0); rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]; L=Lift(F)
    h=SparseMatrix.diag(eye(14),Z(44,44))
    assert zero(h*rb-rb*h)
    f=[L.coordinates(rf*x[0]*B) for x in D.fb]; nr=[x[0]*B for x in a]
    geom=[-L.coordinates(rf*x[0]*h*B) for x in D.fb]
    assert all(zero(x[0]*h) for x in a)
    g=[v.col_join(w) for v,w in zip(f,nr)]
    n,r,ds,odd,even=evaluate_arrows(g)
    assert (n,r,ds,odd,even)==(44,112,[10,8],112,44)
    # The supported subsets after adding geom have zero intersection through its independent odd slot.
    C=B-h*B
    hs=[L.coordinates(rf*x[0]*h*B) for x in D.fb]
    cs=[L.coordinates(rf*x[0]*C).col_join(y[0]*C) for x,y in zip(D.fb,a)]
    joined=[v.col_join(t) for v,t in zip(g,geom)]
    rh,rc,rt=map(rank,(join(hs),join(cs),join(joined)))
    assert (rh,rc,rt)==(64,96,160)
    # Prior checks bind the two partial injective embeddings used for the direct-sum sufficiency argument.
    path=ROOT/'docs/11d-offshell-work/P05'
    pins={'p05_doublet_dilatino_vector_candidate-20261202.json':'f6b92aca1caef45a2107ac95e94f35b7ae8f117c00213af14bdb3d1e6747dccd',
          'six-metric-form-support-20261202.json':'0b9e497dc8173dfa7720790df2f64e35198798305b14074ce36200ac1ae97100',
          'p05_doublet_geometric_graph_support-20261202.json':'0036de774bd81e363694dedc7fdea2bd5d437181e39e958adf13f392c15f7b68'}
    assert all(sha256((path/name).read_bytes()).hexdigest()==digest for name,digest in pins.items())
    print(json.dumps(dict(schema='p05-nr-full-forward-v1',inputs=pins,field='Q(i)',
        direct=dict(inputs=n,generated_odd=r,simple_map_dimensions=ds,stacked_odd=odd,stacked_even=even),
        with_separate_geometric_slot=dict(metric_generated_odd=rh,form_generated_odd=rc,
        total_generated_odd=rt,intersection=rh+rc-rt,ordinary_inputs=B.cols),
        scope='partial forward arrows on generated odd span, at p=e0; not reciprocal closure or an action'),indent=2))
if __name__=='__main__':main()
