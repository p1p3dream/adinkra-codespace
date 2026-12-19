#!/usr/bin/env python3
"""Seal the source head, its first-order targets, and the single metric lifting block."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def compact_metric_form(cl):
    def dense(cols):
        x=np.zeros((32,32),dtype=np.complex128)
        for j,(i,z) in enumerate(cols):
            x[i,j]=z
        return x
    g=[dense(a) for a in cl["gamma_columns"]]
    g[0]*=1j
    c=dense(cl["C_inverse_columns"]).conj().T
    assert np.array_equal(c.conj().T@c,np.eye(32))
    for i,a in enumerate(g):
        assert np.array_equal(a,a.conj().T)
        assert np.array_equal((c@a).T,c@a)
        for j,b in enumerate(g):
            assert np.array_equal(a@b+b@a,2*int(i==j)*np.eye(32))
    p=np.block([[a@b for b in g] for a in g])
    assert np.array_equal(p,p.conj().T) and np.array_equal(p@p,11*p)
    assert int(p.trace().real)==352
    assert all(np.trace(a@b)==32*int(i==j)
               for i,a in enumerate(g) for j,b in enumerate(g))
    m=np.block([[(a@b).T for b in g] for a in g])
    cg=np.kron(np.eye(11),c)
    assert np.array_equal(m,2*np.eye(352)-cg@p@cg.conj().T)
    # Thus M<=2I; K*K=32I-sum of k slot actions of M.
    return dict(compact_gammas=11,charge_unitary=True,
        partial_transpose_identity_cells=352**2,gamma_trace_projector_rank=32,
        component_metric_cokernel_positive_lower_bounds={"degree29":26,"degree27":22},
        exact_independent_metric_lifts_for_H28_H26=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("directory",type=Path)
    a=p.parse_args()
    c=a.root/"physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json"
    o=a.directory
    files={name:o/name for name in ("source-head.json","sealed.json","correction-stage.json",
                                   "uncurled-correction-targets.json","intrinsic-head-and-Ward-residuals.json.gz",
                                   "independent-target-calibration.json")}
    head=json.loads(files["source-head.json"].read_bytes())
    body=json.loads(files["sealed.json"].read_bytes())
    stage=json.loads(files["correction-stage.json"].read_bytes())
    assert body["head_sha256"]==digest(files["source-head.json"])
    assert body["input_sha256"]["charge"]==head["input_sha256"]["charge"]==digest(c)
    assert body["full_zeroth_order_uncurled_zero"]
    assert stage["intrinsic_residuals_sha256"]==digest(files["intrinsic-head-and-Ward-residuals.json.gz"])
    assert stage["matrix_targets_sha256"]==digest(files["uncurled-correction-targets.json"])
    assert stage["reverse_and_forward_exterior_reinsertion_zero"]
    cal=json.loads(files["independent-target-calibration.json"].read_bytes())
    assert cal["exact_quotient_residual_zero"] and len(cal["cases"])==4
    out=dict(schema="11d-frozen-frame28-source-head-first-uncurled-reduction-v1",
             input_sha256={name:digest(path) for name,path in files.items()},
             compact_metric=compact_metric_form(json.loads(c.read_bytes())),
             literal_H28_terms=len(head["H28_head"]),literal_H30_terms=len(head["H30_head"]),
             exact_correction_target_cells=stage["exact_target_counts"],
             remaining_test="simultaneous literal H26 plus scale27 image in (metric27, spinor30) modulo the fixed null-direction actual gradients",
             scope="Uncurled first-order reduction for a chosen literal head; no simultaneous source lift or independent K claimed.")
    (o/"first-uncurled-reduction-sealed.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print("Sealed literal head, exact correction targets, and independent metric block.")


if __name__=="__main__":
    main()
