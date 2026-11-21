#!/usr/bin/env python3
"""Exact one-radical metric right inverses for the graded null tower."""
import argparse
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

from materialize_high_frame_metric_tiles import apply_metric
from reconstruct_high_frame_source_head import Columns
from restrict_high_frame_head_boost import project
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    cl,raw,met,labels,sh,cs,_=normalized_inputs(a.root)
    domain=a.directory/"third-order"
    domain.mkdir(exist_ok=True)
    blocks=[]
    references={}
    for count in range(3,16,2):
        representative={}
        for keys in combinations(range(16),count):
            representative.setdefault(offsets(keys),keys)
        assert set(representative)==set(range(16))
        for chi,act in sorted(representative.items()):
            reducer=Columns()
            actmask=bitmask(act)
            h=ALL^actmask
            want=[(i,j) for i,j in combinations_with_replacement(range(2,11),2)
                  if sh[i]^sh[j]^chi==(16^cs)]
            for r in range(16,32):
                w=h^(1<<r)
                for v in range(1,11):
                    j=(v-1)*32+(16^chi^r^sh[v])
                    z,_=project([(w,j,1,1)],raw,[1]*16+[-1]*16,count)
                    for (w0,j0) in z:
                        assert w0==w and all(chi^r^s^sh[b]==16 for b,s,_ in raw[j0])
                    readout=apply_metric(z,met,labels)
                    assert all(s==h and (i,j) in want for s,i,j in readout)
                    reducer.add({(i,j):q for (_,i,j),q in readout.items()},z)
            basis=[]
            diag=[k for k in want if k[0]==k[1]]
            for k in want:
                if k in diag:
                    if k==diag[0]:
                        continue
                    unit={k:1,diag[0]:-1}
                else:
                    unit={k:1}
                z=reducer.solve(unit)
                assert z is not None
                assert apply_metric(z,met,labels)=={(h,*k):v for k,v in unit.items()}
                # Store source positions by their radical label, independent
                # of the chosen active set within this total XOR.
                basis.append([[list(k),v] for k,v in sorted(unit.items())])
            ranks=[len(want),len(reducer.piv),len(basis)]
            if chi in references:
                assert ranks==references[chi]
            else:
                references[chi]=ranks
            blocks.append(dict(active_population=count,xor=chi,representative=act,
                               full_metric_coordinates=len(want),exact_image_rank=len(reducer.piv),
                               verified_tracefree_unit_targets=len(basis)))
    f=domain/"universal-real-metric-tiles-sealed.json"
    f.write_text(json.dumps(dict(schema="11d-null-line-graded-universal-metric-tiles-v1",
                                  blocks=blocks,verified_single_radical_right_inverse=True,
                                  exact_typed_field="H320",
                                  scope="All tracefree transverse targets at odd active population 3 through 15; actual metric quotient."),
                            sort_keys=True,separators=(",",":"))+"\n")
    print("Exact metric inverse types:",len(blocks),"seal",digest(f),flush=True)


if __name__=="__main__":
    main()
