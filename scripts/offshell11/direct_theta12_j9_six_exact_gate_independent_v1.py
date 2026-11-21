#!/usr/bin/env python3
"""Independent exact five backsolves and one j9/j10 target dual."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j9_six_exact_gate_independent_v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):return json.loads((BASE/name).read_text())
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)


def source_columns(high):
    out=[]
    for free in range(44,50):
        col=[]
        for grade in ("9","10"):
            block=high["responses"][grade]
            cells={index:(q(real),q(imag)) for index,real,imag in
                   block["nonzero_by_free"][str(free)]}
            for row in range(block["targets"]):
                col.extend(cells.get(row,(Fraction(0),Fraction(0))))
        assert len(col)==156
        out.append(col)
    return out


def rank_mod(cols,prime):
    pivots={}
    for col in cols:
        vec={i:value.numerator*pow(value.denominator,-1,prime)%prime
             for i,value in enumerate(col) if value}
        while vec:
            pivot=min(vec)
            if pivot not in pivots:
                inv=pow(vec[pivot],-1,prime)
                pivots[pivot]={i:value*inv%prime for i,value in vec.items()}
                break
            factor=vec[pivot]
            for i,value in pivots[pivot].items():
                updated=(vec.get(i,0)-factor*value)%prime
                if updated:vec[i]=updated
                else:vec.pop(i,None)
    return len(pivots)


def main():
    assert not OUT.exists()
    gate_path=BASE/"theta12_j9_six_exact_gate_v1.json"
    gate=read(gate_path.name)
    assert gate["passed"] and digest(gate_path)=="3508fb765be817ba4fd349aff151f5dc68b58c18a5cee91e72338060b511ecfc"
    for relative,expected in gate["bindings"].items():
        assert digest(ROOT/relative)==expected
    coupled=read("theta12_j8_j9_j10_six_coupled_mod_v1.json")
    assert coupled["passed"] and len(coupled["highgrade_column_rows"])==119
    for relative,expected in coupled["bindings"].items():
        assert digest(ROOT/relative)==expected
    corrections=[[q(value) for value in col[428:]]
                 for col in coupled["highgrade_column_rows"]]
    assert all(len(col)==156 for col in corrections)
    high=read("theta10_six_highgrade_momentum_v1.json")
    sources=source_columns(high)
    assert [rank_mod(corrections,prime) for prime in (65521,65537)]==[76,76]
    assert [rank_mod(corrections+sources,prime) for prime in (65521,65537)]==[77,77]
    for source,sparse in zip(sources[:5],gate["five_backsolve_correction_weights"]):
        terms={index:q(value) for index,value in sparse}
        assert set(terms).issubset(set(gate["pivot_correction_columns"]))
        for row in range(156):
            assert source[row]==sum((weight*corrections[index][row]
                                     for index,weight in terms.items()),Fraction(0))
    dual=[Fraction(0)]*156
    for index,value in gate["dual_sparse_rows"]:
        dual[index]=q(value)
    assert sum(bool(x) for x in dual)==39
    for col in corrections:
        assert sum((a*b for a,b in zip(dual,col)),Fraction(0))==0
    responses=[sum((a*b for a,b in zip(dual,col)),Fraction(0)) for col in sources]
    assert responses==[q(value) for value in gate["dual_source_responses"]]
    assert responses[:5]==[0]*5 and responses[5]==Fraction(-90508,35)
    mutated=corrections[0].copy()
    mutated[gate["extra_target_row"]]+=1
    assert sum((a*b for a,b in zip(dual,mutated)),Fraction(0))==1
    report={"schema":"direct-theta12-j9-six-exact-gate-independent-v1","passed":True,
            "correction_columns":119,"target_rows":156,"correction_rank_mod_two_primes":76,
            "correction_plus_six_rank_mod_two_primes":77,"five_backsolves_all_rows_zero":True,
            "target_dual_support":39,"dual_correction_products_zero":119,
            "dual_source_responses":[str(x) for x in responses],
            "one_cell_mutation_detected":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (gate_path,BASE/"theta12_j8_j9_j10_six_coupled_mod_v1.json",
                             BASE/"theta10_six_highgrade_momentum_v1.json")},
            "scope":"Exact highgrade j9/j10 selected necessary gate for six displayed source-only lines. Five have exact 156-row correction solutions; one target dual detects free49. Prior j<=8 targets and j11 spill remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
