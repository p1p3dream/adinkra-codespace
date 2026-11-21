#!/usr/bin/env python3
"""Join full89 j6 source residuals with exact nuisance corrections."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def rank(columns):
    basis = {}
    for source in columns:
        vector = list(source)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                vector = [x-factor*y for x,y in zip(vector,basis[pivot])]
        pivot = next((i for i,x in enumerate(vector) if x),None)
        if pivot is not None:
            head=vector[pivot]
            new=[x/head for x in vector]
            for old in basis.values():
                factor=old[pivot]
                if factor:
                    for i in range(len(old)):
                        old[i]-=factor*new[i]
            basis[pivot]=new
    return len(basis)


def parse_weights(path):
    result={}
    for line in path.read_text().splitlines()[1:]:
        parts=line.split()
        result[int(parts[0])]={int(col):Fraction(value)
                               for col,value in (item.split(':') for item in parts[1:])}
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--prior-only",action="store_true")
    args=parser.parse_args()
    paths=[]
    def read(name):
        path=BASE/name
        paths.append(path)
        value=json.loads(path.read_text())
        assert value["passed"],name
        return value
    specs=[
        ("source","36",24),
        ("source","126",30),
        ("correction","36",34),
        ("correction","126",65),
    ]
    if not args.prior_only:specs.append(("correction","84n",47))
    responses={}
    targets=None
    for kind,branch,total in specs:
        copies=[]
        for start in range(0,total,8):
            count=min(8,total-start)
            # The first source36 batch was an individual ABI pilot.
            if (kind,branch,start)==("source","36",0):
                first=read("theta12_j6_full89_source_36_copy00_01_v1.json")
                rest=read("theta12_j6_full89_source_36_copy01_07_v1.json")
                batches=(first,rest)
            else:
                batches=(read(f"theta12_j6_full89_{kind}_{branch}_copy{start:02d}_{count:02d}_v1.json"),)
            for batch in batches:
                assert (batch["kind"],batch["branch"])==(kind,branch)
                if targets is None:targets=batch["target_rows"]
                else:assert batch["target_rows"]==targets
                copies.extend([[q(value) for row in column for value in row]
                               for column in batch["responses"]])
        assert len(copies)==total and all(len(v)==178 for v in copies)
        responses[kind,branch]=copies
    assert len(targets)==89
    relations=read("theta10_j0123_lift_relation_basis.json")
    scalar=read("theta12_full_j5_exact_survivor_scalar_v1.json")
    source_labels=[tuple(x) for x in relations["source_labels"]]
    correction_path=BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    null_path=BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths.extend((correction_path,null_path))
    correction=parse_weights(correction_path)
    null=parse_weights(null_path)
    assert len(null)==82
    branches={"36":(432,465),"126":(568,632)}
    def add(out,values,weight):
        for i,value in enumerate(values):out[i]+=weight*value
    source_residual=[]
    for free in (30,31):
        out=[Fraction(0)]*178
        for index,relation_weight in relations["fifty_joint_relations"][free]:
            if index<249:continue
            for source_index,source_weight in relations["p0_kernel_vectors"][index-249]:
                k,typ,branch,copy=source_labels[source_index]
                if k==6:
                    assert branch in branches
                    add(out,responses["source",branch][copy],
                        q(relation_weight)*q(source_weight))
        for column,weight in correction[free].items():
            for branch,(first,last) in branches.items():
                if first<=column<=last:
                    add(out,responses["correction",branch][column-first],weight)
        source_residual.append(out)
    nuisance=[]
    null_labels=[]
    for free,vector in null.items():
        if not any(first<=column<=last for column in vector
                   for first,last in branches.values()):continue
        out=[Fraction(0)]*178
        for column,weight in vector.items():
            for branch,(first,last) in branches.items():
                if first<=column<=last:
                    add(out,responses["correction",branch][column-first],weight)
        nuisance.append(out);null_labels.append(free)
    assert len(nuisance)==39
    if not args.prior_only:
        nuisance.extend(responses["correction","84n"])
    assert len(nuisance)==(39 if args.prior_only else 86)
    correction_rank=rank(nuisance)
    joined_rank=rank(nuisance+source_residual)
    index=[scalar["source_kernel_free_relation_indices"].index(free)
           for free in (30,31)]
    j5_rows=[[q(scalar["scalar_rows"][row][col]) for col in index]
             for row in (14,16)]
    assert rank(j5_rows)==2
    report={
        "schema":("direct-splitting-fourform330-theta12-j6-full89-fixed2-prior-only-v1"
                  if args.prior_only else
                  "direct-splitting-fourform330-theta12-j6-full89-fixed2-join-v1"),
        "passed":True,
        "target_invariant_channels":89,
        "real_imag_target_rows":178,
        "prior_correction_null_active_columns":39,
        "k7_84n_correction_columns":0 if args.prior_only else 47,
        "nuisance_columns":len(nuisance),
        "nuisance_rank":correction_rank,
        "nuisance_plus_two_source_rank":joined_rank,
        "two_source_quotient_rank":joined_rank-correction_rank,
        "j5_scalar_minor":[(j5_rows[0][0]*j5_rows[1][1]-
                            j5_rows[0][1]*j5_rows[1][0]).numerator,
                           (j5_rows[0][0]*j5_rows[1][1]-
                            j5_rows[0][1]*j5_rows[1][0]).denominator],
        "prior_null_active_labels":null_labels,
        "source_residuals":[[[x.numerator,x.denominator] for x in v]
                            for v in source_residual],
        "bindings":{str(path.relative_to(ROOT)):digest(path) for path in paths},
        "boundary":("Full89 selected invariant j6 target for two displayed j5-scalar sources. "
                    "This preliminary variant includes only the 39 prior correction-null "
                    "directions, not available k7/84n corrections; a positive quotient "
                    "is not a no-lift obstruction."
                    if args.prior_only else
                    "Full89 selected invariant j6 target in W16 copy1-copy3 and W128 copy0, for two displayed j5-scalar sources. The 39 prior correction-null and47 k7/84n nuisance columns are exact. A positive quotient excludes only this displayed source plane; a zero quotient is not a completed lift or full 42-source statement."),
    }
    out=BASE/("theta12_j6_full89_fixed2_prior_only_v1.json" if args.prior_only
              else "theta12_j6_full89_fixed2_join_v1.json")
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(out.relative_to(ROOT)),"sha256":digest(out),
                      "nuisance_rank":correction_rank,"joined_rank":joined_rank,
                      "source_quotient_rank":joined_rank-correction_rank}))


if __name__=="__main__":main()
