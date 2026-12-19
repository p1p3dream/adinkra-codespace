"""Cost only: estimate word plans on transverse dominant chart weights, with no transported read."""
from collections import Counter
from hashlib import sha256
import json
import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_traceless_shapovalov import Plan

def main():
    root = B.D.R.DIR
    src = root/'p05_full32_metric_top_chart-20261203.json'
    sealed = root/'p05_full32_metric_b8_traceless_slices-20261203.json'
    info = json.loads(sealed.read_bytes())
    chart = json.loads(src.read_bytes())
    F = B.Frame()
    vs = {v for row in chart['chart_rows'] for v,_ in B.decompose_label(row)[1]}
    weights = {sum(B.WW[t] for t in k[:4])+F.geo['vweights'][k[4]] for v in vs for k in F.arg(v)}
    hull = weights | {8-w for w in weights}
    reps = Counter((w[0],*sorted(map(abs,w[1:]),reverse=True)) for w in map(B.unpack,hull))
    dom = set(map(B.ew,reps))
    base = json.loads((root/'p05_full32_metric_b8_traceless_block-20261203.json').read_bytes())
    cases = {}
    for row in base['inventory']:
        H = tuple(row['highest_weight'])
        key = ''.join(map(str,H))
        if H[0]<2 or key in info['complete_types']: continue
        try:
            x=Plan(F,H,dom)
            cases[key]={'work':x.work,'word_nodes':len(x.path),'pairings':row['pairings']}
        except RuntimeError as err:
            cases[key]={'guard':str(err),'pairings':row['pairings']}
    assert len(reps)==11 and sum(v['pairings'] for v in cases.values())==41
    print(json.dumps({'bound_slices':sha256(sealed.read_bytes()).hexdigest(),
        'bound_chart':sha256(src.read_bytes()).hexdigest(),'original_weights':len(weights),
        'with_pairing_partners':len(hull),'dominant_weights':sorted(reps),
        'plans':cases,'scope':'Abstract word plan only. No Weyl transport or new chart columns tested.'},indent=2))

if __name__=='__main__':main()
