#!/usr/bin/env python3
"""Count sparse abstract source queries for adjoint theta10 correction evaluation."""
import json
import itertools
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


def main():
    target=json.loads(batch.PAIR.read_text())
    w=json.loads(batch.W.read_text())
    _,inverse=batch.probe.actions()
    query=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors']['128']['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*28+exterior_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for beta in range(32):
                    if tmask>>beta&1:continue
                    smask=tmask|(1<<beta)
                    orientation=-1 if (smask&((1<<beta)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        cr,ci=batch.multiply((wr,wi),(ar,ai))
                        cr*=orientation;ci*=orientation
                        if cr or ci:query[smask][form].append((rowid,cr,ci))
    exts=list(itertools.combinations(range(9),4))
    ext_index={ext:i for i,ext in enumerate(exts)}
    forms=defaultdict(list)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        source_index=ext_index[paired]
        for form,coefficient in batch.image.vector_transport(ext,'126').items():
            er,ei=batch.image.gaussian(metric*coefficient)
            forms[batch.FORMS[form]].append((source_index,er,ei))
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=batch.scalar.frame();spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    inverse_spinor={}
    for factor in range(2):
        for abstract,(physical,sign) in enumerate(spinor[factor]):
            if physical in inverse_spinor:raise AssertionError('physical label duplicate')
            inverse_spinor[physical]=(factor,abstract)
    source_keys=set();abstract_terms=0;row_terms=0
    per_ext=defaultdict(set)
    for mask,by_form in query.items():
        radial=tuple(sorted(inverse_spinor[physical][1]
                            for physical in range(32) if mask>>physical&1
                            and inverse_spinor[physical][0]==0))
        active=tuple(sorted(inverse_spinor[physical][1]
                            for physical in range(32) if mask>>physical&1
                            and inverse_spinor[physical][0]==1))
        if len(radial)!=3 or len(active)!=7:continue
        source_keys.add((radial,active))
        for form,rows in by_form.items():
            for ext,_,_ in forms.get(form,()):
                per_ext[ext].add((radial,active))
                abstract_terms+=1
                row_terms+=len(rows)
    print(json.dumps({'physical_masks':len(query),'physical_form_queries':sum(map(len,query.values())),
                      'abstract_source_keys':len(source_keys),'external_source_keys':sum(map(len,per_ext.values())),
                      'abstract_form_terms':abstract_terms,'target_row_terms':row_terms,
                      'external_supports':{str(k):len(v) for k,v in per_ext.items()}},sort_keys=True))


if __name__=='__main__':main()
