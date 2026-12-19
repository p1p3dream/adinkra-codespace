"""Necessary preflight for a changed gauge complex retaining ordinary input/odd subspaces."""
import json
from p05_doublet_gauge_spin32 import Data,Fiber,Lift,MTR,EXT
from p05_six_silent_one_form_exact import ns,piv,evaluate_arrows

def main():
    D=Data();gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0); rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; L=Lift(rf[:,piv(rf)]); raw=D.B*B
    old=[L.coordinates(rf*v[0]*B) for v in D.fb]
    deg=[sum(x<5 for x in t) for t in MTR+EXT[3]]
    result={}
    for label,keep in [('scalar',{0}),('one_form',{1}),('two_form',{2}),('all_nonscalars',{1,2})]:
        ix=[i for i,d in enumerate(deg) if d not in keep]
        U=ns(raw[ix,:]); n,r,h,odd,even=evaluate_arrows([f*U for f in old])
        expected={'scalar':(8,40,[32,32],32,4),'one_form':(24,64,[4,0],32,16),
                  'two_form':(12,40,[0,8],40,12),'all_nonscalars':(36,72,[2,0],16,8)}
        assert (n,r,h,odd,even)==expected[label]
        result[label]=dict(inputs=n,generated_odd=r,exact_Hom=h,odd_separated=odd,
                           even_separated=even,partial_forward_pass=odd==r and even==n)
    print(json.dumps(dict(schema='p05-untouched-types-v1',field='Q(i)',time_fibre=True,cases=result),indent=2))
if __name__=='__main__':main()
