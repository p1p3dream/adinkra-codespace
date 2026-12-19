"""Evaluate injectivity on pure metric and pure three-form inputs separately."""
import json
from p05_six_silent_one_form_exact import measure

def main():
    result={}
    # Pin the independently reviewed receipt, including the common odd kernel.
    expected = {
        'pure_metric': (12, 64, [28, 24], 64, 12, 0),
        'pure_three_form': (32, 80, [6, 0], 32, 12, 48),
    }
    for key, reference in expected.items():
        n,r,h,y,x=measure(key)
        measured = (n, r, h, y, x, r-y)
        if measured != reference:
            raise AssertionError(f'{key}: expected {reference}, measured {measured}')
        result[key]=dict(inputs=n,generated_odd=r,simple_map_dimensions=h,
                         stacked_odd_rank=y,stacked_even_rank=x,unseen_odd=r-y)
    print(json.dumps(dict(schema='p05-metric-form-support-evaluation-v1',field='Q(i)',
                          cases=result),indent=2))
if __name__=='__main__':main()
