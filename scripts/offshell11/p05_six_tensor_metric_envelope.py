"""Can arbitrary metric couplings rescue a source seeing the two tensors and two scalars?"""
import json
from hashlib import sha256
from sympy import SparseMatrix
from p05_doublet_gauge_spin32 import Data,Fiber,Lift,MTR,EXT,ROOT
from p05_six_silent_one_form_exact import piv,ns,evaluate_arrows
from p05_doublet_tensor_gauge_candidate import bind_source

def main():
    d=Data();gb,gf,_=d.gauge_coefficients()
    rb,_=Fiber.time_section(d.B,gb[0],d.b0);rf,_=Fiber.time_section(d.F,gf[0],d.f0)
    b=rb[:,piv(rb)]; y=rf[:,piv(rf)]; raw=d.B*b; l=Lift(y)
    old=[l.coordinates(rf*a[0]*b) for a in d.fb]
    read,new,_,_,_=bind_source(d)
    s=SparseMatrix.vstack(*(r*b for r in read))
    # In the pure-time temporal gauge the native two-form readouts contain only spatial components.
    assert len(piv(s))==14
    metric=raw[:len(MTR),:]
    form_scalars=raw[[len(MTR)+k for k,t in enumerate(EXT[3]) if all(i>=5 for i in t)],:]
    cases={}
    for label,obs in [('all_metric_and_native_tensor_inputs',SparseMatrix.vstack(metric,s)),
                      ('also_all_remaining_scalars',SparseMatrix.vstack(metric,s,form_scalars))]:
        u=ns(obs); n,r,h,odd,even=evaluate_arrows([f*u for f in old])
        cases[label]=dict(support_rank=44-n,silent_input_dimension=n,old_generated_odd=r,
                          exact_Hom_dimensions=h,stacked_odd_rank=odd,stacked_even_rank=even)
    # If every further correction is metric-only, its rows vanish on pure form input.
    # Test the actual fixed tensor variation there, not hypothetical coefficients.
    u=ns(metric)
    n,r,h,odd,even=evaluate_arrows([a.col_join(v[0]*b)*u for a,v in zip(old,new)])
    actual=dict(pure_form_inputs=n,generated_odd=r,exact_Hom_dimensions=h,
                stacked_odd_rank=odd,stacked_even_rank=even)
    assert [(v['silent_input_dimension'],v['old_generated_odd'],v['exact_Hom_dimensions'],
             v['stacked_odd_rank'],v['stacked_even_rank']) for v in cases.values()]==[
                 (18,64,[26,16],64,18),(16,48,[10,0],48,16)]
    assert (n,r,h,odd,even)==(32,88,[20,16],40,12)
    receipt=ROOT/'docs/11d-offshell-work/P05/p05_doublet_tensor_gauge_candidate-20261202.json'
    assert sha256(receipt.read_bytes()).hexdigest()=='eebee67541b7faebb2dfb172ce7d27aa2c47728aabe0234f7568dffd5cb4a39d'
    print(json.dumps(dict(schema='p05-six-tensor-metric-envelope-v1',field='Q(i)',support_only_cases=cases,fixed_tensor_plus_arbitrary_metric_test=actual),indent=2))
if __name__=='__main__':main()
