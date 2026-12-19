"""Bind the angular reconstruction to finished coefficient receipts. No cofactor replay."""
from fractions import Fraction
import argparse
import json
from hashlib import sha256
from pathlib import Path

base = Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
refs = {}
def read(stem):
    name = stem+"-20261203.json"
    raw = (base/name).read_bytes()
    refs[name] = sha256(raw).hexdigest()
    return json.loads(raw)

parser=argparse.ArgumentParser()
parser.add_argument("--through",choices=("1,1","2,1","3,1","2,2","3,2","4,2","3,3"),default="1,1",
                    help="last sealed coefficient to include (default replays the original receipt)")
through=parser.parse_args().through

rule=read("p05_full32_metric_radial_switch_rule")
axis=read("p05_full32_nonminimal_metric_single_plane")
mixed=read("p05_full32_nonminimal_metric_mixed_t2h2")
assert refs["p05_full32_nonminimal_metric_single_plane-20261203.json"] == mixed["bound_receipt_sha256"]["p05_full32_nonminimal_metric_single_plane-20261203.json"]
p=mixed["prime"]
n=mixed["finite_comparison_numerator_t2h2"]
m0,m2,m4=rule["known_axis_coefficients_mod65521"]
assert (n-12*m2+36*m0)%p == mixed["finite_comparison_overlap_series_t2h2"]
seen={(0,0):m0,(1,0):m2,(2,0):m4,(1,1):n}
def load_coefficient(pair, stem, field):
    receipt=read(stem)
    for name,digest in receipt["bound_receipt_sha256"].items():
        if name not in refs:
            read(name.removesuffix("-20261203.json"))
        assert refs[name]==digest
    assert receipt["prime"]==p
    seen[pair]=receipt[field]
    return receipt
if through in ("2,1","3,1","2,2","3,2","4,2","3,3"):
    latest=load_coefficient((2,1),"p05_full32_nonminimal_metric_mixed_t4h2","finite_comparison_numerator_t4h2")
if through in ("3,1","2,2","3,2","4,2","3,3"):
    latest=load_coefficient((3,1),"p05_full32_nonminimal_metric_n31_stream","finite_comparison_numerator_t6h2")
if through in ("2,2","3,2","4,2","3,3"):
    latest=load_coefficient((2,2),"p05_full32_nonminimal_metric_n22_stream","finite_comparison_numerator_t4h4")
if through in ("3,2","4,2","3,3"):
    latest=load_coefficient((3,2),"p05_full32_nonminimal_metric_n32_native","orthogonal_N32")
    transfer=read("p05_full32_metric_independent_axis_transfer")
    assert seen[(3,2)] == ((latest["independent_N32"]-transfer["N32_ind_offset_mod_p"])
                           * transfer["inverse_multiplier_mod_p"]) % p
if through in ("4,2","3,3"):
    latest=load_coefficient((4,2),"p05_full32_nonminimal_metric_n42_reversal","orthogonal_N42")
    keys=list(map(tuple,transfer["keys"]))
    row=list(map(Fraction,transfer["rows_N_ind_in_terms_of_N_orth"][keys.index((4,2))]))
    assert all(key in seen for key,c in zip(keys,row) if c)
    total=sum(c*seen[key] for key,c in zip(keys,row) if c)
    assert total.numerator * pow(total.denominator,-1,p) % p == latest["independent_N42"]
if through=="3,3":
    stem="p05_full32_nonminimal_metric_n33_spin_durable"
    last=read(stem)
    name=stem+"-20261203.verify.json"
    raw=(base/name).read_bytes()
    refs[name]=sha256(raw).hexdigest()
    checked=json.loads(raw)
    assert checked["run_receipt_sha256"]==refs[stem+"-20261203.json"]
    assert last["prime"]==p
    for k in ("cofactor_ranges","cofactor_coverage","raw_N33","independent_N33","orthogonal_N33"):
        assert last[k]==checked[k]
    assert checked["cofactor_coverage"]==[0,last["request_manifest"]["requests"]]
    seen[(3,3)]=last["orthogonal_N33"]
    row=map(Fraction,transfer["rows_N_ind_in_terms_of_N_orth"][keys.index((3,3))])
    total=sum(c*seen[key] for key,c in zip(keys,row))
    assert total.numerator*pow(total.denominator,-1,p)%p==last["independent_N33"]
terms=[];missing=[]
for pair,w in zip(rule["exponents_in_t2_h2"],rule["weights_mod65521"]):
    if tuple(pair) in seen:
        val=seen[tuple(pair)]
        terms.append({"pair":pair,"value":val,"weight":w,"contribution":val*w%p})
    else:
        missing.append({"pair":pair,"weight":w})
partial=sum(t["contribution"] for t in terms)%p
if through=="1,1":
    assert (partial,len(missing))==(65183,6)
elif through=="2,1":
    assert (partial,len(missing))==(latest["switch_rule_partial_sum"],5)==(6473,5)
elif through=="3,1":
    assert (partial,len(missing))==(latest["switch_rule_partial_sum"],4)==(30227,4)
elif through=="2,2":
    assert (partial,len(missing))==(latest["switch_rule_partial_sum"],3)==(14564,3)
elif through=="3,2":
    assert (partial,len(missing))==(latest["switch_rule_partial_sum"],2)==(42444,2)
elif through=="4,2":
    assert (partial,len(missing))==(latest["switch_rule_partial_sum"],1)==(41179,1)
else:
    assert (partial,len(missing))==(62256,0)
    # Recover the full switch numerator by the two symmetries. Evaluate it
    # directly at the original 28 nodes without using the ten switch weights.
    def mod(v):
        q=Fraction(v)
        return q.numerator*pow(q.denominator,-1,p)%p
    coeff={}
    for (a,b),v in seen.items():
        for pair in ((a,b),(b,a),(6-a,6-b),(6-b,6-a)):
            assert coeff.setdefault(pair,v)==v
    assert set(coeff)=={(a,b) for a in range(7) for b in range(7) if abs(a-b)<=2}
    direct=read("p05_full32_metric_radial_projector")
    evaluations=[]
    for t,h in direct["nodes_half_angle_tangents"]:
        T,H=mod(t)**2%p,mod(h)**2%p
        num=sum(v*pow(T,a,p)*pow(H,b,p) for (a,b),v in coeff.items())
        evaluations.append(num*pow((1+T)*(1+H),-6,p)%p)
    direct_result=sum(mod(w)*v for w,v in zip(direct["weights"],evaluations))%p
    assert len(evaluations)==len(direct["weights"])==28 and direct_result==partial
print(json.dumps({"bound_sha256":refs,"prime":p,"normalization":"finite-comparison spin-switch numerator","known_terms":terms,"weighted_partial":partial,"missing":missing,"projected_scalar":partial if not missing else None,**({"nodes_28_from_reconstruction":evaluations,"original_projector_read":direct_result} if not missing else {})},indent=2))
