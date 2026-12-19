#!/usr/bin/env python3
"""One exact nonzero k2/84p selected cell and structural-zero controls."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
TRANSPORT=BASE/"theta8_transport_k2_84_0_4.json.gz"
SELECTED=BASE/"theta8_selected_k2_84_0_4.json.gz"
ZERO36=BASE/"theta8_selected_k2_36_0_4.json.gz"
ZERO126=BASE/"theta8_selected_k2_126_0_2.json.gz"
SUPPORT=BASE/"theta8_structural_support_independent_audit.json"
OUT=BASE/"theta8_k2_cell_independent_audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    with gzip.open(TRANSPORT,"rt") as handle:transport=json.load(handle)["rows"]
    with gzip.open(SELECTED,"rt") as handle:selected=json.load(handle)["columns"]
    target=selected[0]["rows"][0]
    assert selected[0]["branch"]=="84p" and selected[0]["copy"]==0
    a,alpha,triple,expected_real,expected_imag=target
    assert (a,alpha,triple)==(2,16,51773632)
    phase=json.loads((ROOT/"docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    g,c,h=scalar.frame();t=cd.charge_dual();spinor=prior.spinor_maps(g,c,phase,t)
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gamma]
    exts=list(itertools.combinations(range(9),lowering.LENGTHS["84"]))
    ext_index={ext:i for i,ext in enumerate(exts)}
    action={}
    value=0j
    source_hits=0
    action_hits=0
    source_masks={triple|(1<<beta):beta for beta in range(32) if not triple&(1<<beta)}
    for ext in exts:
        paired,metric_factor=prior.inverse_form_metric(ext)
        records=transport[ext_index[paired]][0]
        forms=prior.vector_transport(ext,"84p")
        for radical,active,numerator,denominator in records:
            mapped=[spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels=tuple(index for index,_ in mapped)
            orientation=prior.sign(labels)
            if not orientation:
                continue
            mask=sum(1<<index for index in labels)
            beta=source_masks.get(mask)
            if beta is None:
                continue
            source_hits+=1
            coeff=orientation*metric_factor*numerator/denominator
            for _,component in mapped:
                coeff*=complex(*component)
            derivative_sign=-1 if (mask&((1<<beta)-1)).bit_count()&1 else 1
            for form,external_coeff in forms.items():
                if form not in action:
                    _,raw=jet.matrices(gamma,c,metric,form)
                    projected,_=jet.project(raw,dual,metric)
                    action[form]=projected[a][alpha,beta]
                gate=action[form]
                if gate:
                    value+=coeff*external_coeff*derivative_sign*gate
                    action_hits+=1
    observed=prior.gaussian(value)
    assert observed==(expected_real,expected_imag)==(-1408,0)
    structural=json.loads(SUPPORT.read_text())
    assert structural["passed"]
    assert structural["possible_residual_coordinates"]["2"]["36"]==0
    assert structural["possible_residual_coordinates"]["2"]["126"]==0
    zero_columns={}
    for label,path in (("36",ZERO36),("126",ZERO126)):
        with gzip.open(path,"rt") as handle:columns=json.load(handle)["columns"]
        assert columns and all(not column["rows"] for column in columns)
        zero_columns[label]=len(columns)
    report={"schema":"direct-splitting-fourform330-theta8-k2-cell-independent-audit-v1",
            "passed":True,"selected_cell":[a,alpha,triple,*observed],
            "source_records_matching_one_derivative_step":source_hits,
            "nonzero_external_action_contributions":action_hits,
            "structural_zero_column_counts":zero_columns,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                            for path in (TRANSPORT,SELECTED,ZERO36,ZERO126,SUPPORT)},
            "scope":"Independent one-cell physical/Morita/inverse-form-metric/P320 derivative replay for k2/84p copy0, plus full payload emptiness for k2/36 and k2/126 under the audited structural support theorem. Necessary stride64 selected-row screen only; no full theta8 lift or off-support equality."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),observed,source_hits,action_hits)


if __name__=="__main__":main()
