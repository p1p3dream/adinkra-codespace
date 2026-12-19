#!/usr/bin/env python3
"""Two-row necessary test of the unique invariant quadratic multiplication lift."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta9_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_primal_variance_canary as lie
import direct_splitting_fourform330_d1_320_higher_character as character
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'theta9_residual_probe.json'
OUT = BASE / 'theta10_omega_gate.json'
J = [1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def omega_derivative():
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,h = scalar.frame()
    spinor = image.spinor_maps(g,c,phase,cd.charge_dual())
    derivative = defaultdict(list)
    terms = []
    for i, sign in enumerate(J):
        r, rp = spinor[0][i]
        a, ap = spinor[1][15-i]
        if r == a:
            raise AssertionError('cross-factor collision')
        z = sign * complex(*rp) * complex(*ap)
        if r > a:
            r,a = a,r
            z = -z
        re,im = image.gaussian(z)
        terms.append([r,a,re,im])
        derivative[r].append((a,re,im))
        derivative[a].append((r,-re,-im))
    if len(terms) != 16:
        raise AssertionError('omega dimension')
    return derivative, terms, phase_path


def main():
    data = json.loads(DEFECT.read_text())
    if not data['passed']:
        raise AssertionError('defect probe')
    rows = [data['first_nonzero'], data['control_row']]
    if any(row is None for row in rows):
        raise AssertionError('missing defect rows')
    derivative, terms, phase_path = omega_derivative()
    weights = list(itertools.product((-1,1),repeat=4))*2
    character_rows = [{(0,0,0,0):1},{},{}]
    for weight in weights:
        for degree in (2,1):
            for old,count in list(character_rows[degree-1].items()):
                new = tuple(old[i]+weight[i] for i in range(4))
                character_rows[degree][new] = character_rows[degree].get(new,0)+count
    rho,weyl = character.weyl_signed_rho()
    scalar_multiplicity = character.multiplicity(character_rows[2],rho,weyl,(0,0,0,0))
    if scalar_multiplicity != 1:
        raise AssertionError('invariant quadratic uniqueness')
    omega_source = {((),(1<<r)|(1<<a)):complex(re,im)
                    for r,a,re,im in terms}
    h = scalar.frame()[2]
    lie_checks = {f'{i},{j}':lie.lie_residual(omega_source,h,i,j)
                  for i,j in itertools.combinations(range(9),2)}
    if any(lie_checks.values()):
        raise AssertionError('omega not Spin9 invariant')
    firstkey = next(iter(omega_source))
    omega_source[firstkey] += 1
    mutation_residual = lie.lie_residual(omega_source,h,0,8)
    if not mutation_residual:
        raise AssertionError('omega Lie mutation inactive')
    _, inverse = probe.actions()
    queries = defaultdict(list)
    for rowid, (a,alpha,target,_,_) in enumerate(rows):
        for beta, additions in derivative.items():
            for theta,wr,wi in additions:
                if not (target >> theta & 1):
                    continue
                source_mask = target ^ (1 << theta)
                orientation = -1 if (source_mask & ((1 << theta)-1)).bit_count() & 1 else 1
                for form,ar,ai in inverse[a,alpha,beta]:
                    cr = orientation * (wr*ar-wi*ai)
                    ci = orientation * (wr*ai+wi*ar)
                    if cr or ci:
                        queries[form,source_mask].append((rowid,cr,ci))
    values = [[0,0] for _ in rows]
    records = 0
    hits = 0
    for path in probe.SOURCES:
        for form, mask, re, im in probe.records(path):
            for rowid, cr, ci in queries.get((form,mask), ()):
                probe.add_complex(values[rowid],re,im,cr,ci)
                hits += 1
            records += 1
    # A common Gaussian-rational scale requires the complex 2x2 determinant zero.
    r0 = complex(*rows[0][3:]); r1 = complex(*rows[1][3:])
    v0 = complex(*values[0]); v1 = complex(*values[1])
    determinant = r0*v1-r1*v0
    dr,di = image.gaussian(determinant)
    image_zero = v0==0 and v1==0
    defect_zero = r0==0 and r1==0
    lift_possible = (defect_zero if image_zero else dr==0 and di==0)
    if lift_possible:
        raise AssertionError('quadratic multiplication ansatz not excluded')
    report = {
        'schema':'direct-splitting-fourform330-320-theta10-omega-two-row-v1',
        'passed':True,'omega_physical_terms':terms,
        'invariant_quadratic_multiplicity':scalar_multiplicity,
        'omega_cartesian_lie_generators_checked':len(lie_checks),
        'omega_cartesian_lie_nonzero_residuals':sum(lie_checks.values()),
        'omega_single_coefficient_mutation_H0_H8_residuals':mutation_residual,
        'defect_rows':rows,'omega_lift_image_rows':values,
        'defect_vs_omega_determinant':[dr,di],
        'omega_image_zero_on_both_rows':image_zero,
        'defect_nonzero_on_rows':not defect_zero,
        'two_row_lift_possible':lift_possible,
        'physical_records_scanned':records,'relevant_action_hits':hits,
        'bindings':{str(path.relative_to(ROOT)):sha(path) for path in
                    [DEFECT,probe.ACTIONS,phase_path,*probe.SOURCES]},
        'boundary':'Only the one-dimensional invariant quadratic multiplication ansatz A10=omega wedge A8 is screened on two target rows. Nonzero determinant excludes this ansatz, not arbitrary theta-ten corrections. It assumes the already certified d0 A8=0 for the Leibniz reduction.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'omega_rows':values,'determinant':[dr,di]}))


if __name__=='__main__':
    main()
