//! An ordinary Weyl-curvature readout of the matched literal Eq. (25) metric.
//! This does not use the additional geometric X2 or X5 hook equations.

use super::*;
use crate::eleven_dimensional_bridge::{
    VectorSpinorTargetBasisState, vector_spinor_target_basis_states,
    vector_spinor_target_dual_basis_states,
};

type Q = ExactQi;
const V: usize = VECTOR_DIMENSION;
const S: usize = SPINOR_DIMENSION;

fn q(x: i64) -> Q {
    Q::from_integer(x)
}

fn scalar(a: &[Q; V], b: &[Q; V], lorentz: bool) -> Q {
    let mut z = Q::zero();
    for j in 0..V {
        z.add_assign(
            &a[j]
                .multiply(&b[j])
                .scaled(&r(if lorentz { lorentz_sign(j) } else { 1 })),
        );
    }
    z
}

fn directions() -> ([Q; V], [Q; V]) {
    let mut x = std::array::from_fn(|_| Q::zero());
    let mut y = x.clone();
    x[0] = q(1);
    x[1] = q(1);
    y[2] = q(1);
    y[3] = q(1).times_i();
    assert!(
        scalar(&x, &x, true).is_zero()
            && scalar(&x, &y, true).is_zero()
            && scalar(&y, &y, true).is_zero()
    );
    (x, y)
}

type SparseAxis = Vec<Vec<(usize, Q)>>;

#[cfg(test)]
pub(super) fn ordinary_curvature_primal_charts() -> (SparseAxis, SparseAxis, Vec<[Q; V]>) {
    let s = sparse_spinor_columns(true);
    let (p, bad) = cartesian_momentum_join(&s);
    assert_eq!(bad, 0);
    (s, vector_columns(), p)
}

fn quotient(n: &Q, d: &Q) -> Q {
    let square = d.real * d.real + d.imaginary * d.imaginary;
    assert_ne!(square, r(0));
    n.multiply(&Q {
        real: d.real / square,
        imaginary: -d.imaginary / square,
    })
}

fn sparse_spinor_columns(lower: bool) -> SparseAxis {
    let join = cached_b5_majorana_target_join();
    let c = real_charge();
    (0..S)
        .map(|j| {
            (0..S)
                .filter_map(|a| {
                    let mut z = Q::zero();
                    if lower {
                        for b in 0..S {
                            let y = &join.spinor_to_majorana[b][j];
                            if c[a][b] != 0 {
                                z.add_assign(
                                    &Q {
                                        real: y.re,
                                        imaginary: y.im,
                                    }
                                    .scaled(&r(i64::from(c[a][b]))),
                                );
                            }
                        }
                    } else {
                        let y = &join.spinor_to_majorana[a][j];
                        z = Q {
                            real: y.re,
                            imaginary: y.im,
                        };
                    }
                    (!z.is_zero()).then_some((a, z))
                })
                .collect()
        })
        .collect()
}

// Substitute the actual raw spinor operators as D_cart = M D_B5.
// Recover the compatible momentum substitution from all brackets at once.
// This is stricter than matching one Cartan weight or an overall phase.
fn cartesian_momentum_join(spinor: &SparseAxis) -> (Vec<[Q; V]>, usize) {
    use crate::eleven_dimensional_superderivative_normal_form::{
        CanonicalSuperPolynomial, translation_action,
    };
    let unit = CanonicalSuperPolynomial::scalar(Q::one());
    let mut chart: Vec<Vec<[Q; V]>> = (0..S)
        .map(|_| (0..S).map(|_| std::array::from_fn(|_| Q::zero())).collect())
        .collect();
    for a in 0..S {
        for b in 0..S {
            for (m, z) in translation_action(a, b, &unit).unwrap().terms {
                assert_eq!(m.exterior_spinor_mask, 0);
                let e = &m.momentum.exponents;
                let t = e.iter().position(|&n| n != 0).unwrap();
                assert_eq!(e[t], 1);
                assert_eq!(e.iter().filter(|&&n| n != 0).count(), 1);
                chart[a][b][t] = z;
            }
        }
    }
    for i in 0..V {
        for j in 0..V {
            let mut z = Q::zero();
            for v in chart.iter().flatten() {
                z.add_assign(&v[i].multiply(&Q {
                    real: v[j].real,
                    imaginary: -v[j].imaginary,
                }));
            }
            assert_eq!(z, q(if i == j { 32 } else { 0 }));
        }
    }
    let primal=crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    let mut maps = vec![std::array::from_fn(|_| Q::zero()); V];
    let mut bad = 0;
    for (w, b) in primal.iter().enumerate() {
        let mut actual = vec![vec![Q::zero(); S]; S];
        for f in 0..S {
            for g in 0..S {
                let x = Q {
                    real: b[f][g].re,
                    imaginary: b[f][g].im,
                };
                if x.is_zero() {
                    continue;
                }
                for (a, u) in &spinor[f] {
                    for (z, v) in &spinor[g] {
                        actual[*a][*z].add_assign(&x.multiply(&u.multiply(v)));
                    }
                }
            }
        }
        for mu in 0..V {
            let mut s = Q::zero();
            for a in 0..S {
                for z in 0..S {
                    let y = &chart[a][z][mu];
                    s.add_assign(&actual[a][z].multiply(&Q {
                        real: y.real,
                        imaginary: -y.imaginary,
                    }));
                }
            }
            maps[mu][w] = s.scaled(&rr(1, 32));
        }
        for a in 0..S {
            for z in 0..S {
                let mut predicted = Q::zero();
                for mu in 0..V {
                    predicted.add_assign(&chart[a][z][mu].multiply(&maps[mu][w]));
                }
                bad += usize::from(predicted != actual[a][z]);
            }
        }
    }
    (maps, bad)
}

#[test]
fn actual_ordinary_weyl_momentum_chart_matches_the_primal_bracket() {
    let lower = sparse_spinor_columns(true);
    let raw = sparse_spinor_columns(false);
    let (map, k) = cartesian_momentum_join(&lower);
    let (raw_map, l) = cartesian_momentum_join(&raw);
    eprintln!("actual matched lower vs unlowered bracket residuals {k}, {l}");
    let matrix = |m: Vec<[Q; V]>| {
        m.into_iter()
            .map(|r| r.map(|z| pack(&z)))
            .collect::<Vec<_>>()
    };
    if let Some(out) = std::env::var_os("ADYNKRA_FK_ORDINARY_WEYL_MOMENTUM_CHART") {
        std::fs::write(
            out,
            serde_json::to_vec_pretty(&serde_json::json!({
                "schema":"11d-ordinary-weyl-literal-momentum-chart-v1",
                "checked_bracket_cells_per_variant":V*S*S,
                "matched_lower_bracket_residuals":k,"unlowered_bracket_residuals":l,
                "matched_lower_cartesian_momentum_in_B5":matrix(map),
                "unlowered_cartesian_momentum_in_B5":matrix(raw_map),
            }))
            .unwrap(),
        )
        .unwrap();
    }
    assert_eq!(k, 0);
}

fn vector_columns() -> SparseAxis {
    let join = cached_b5_majorana_target_join();
    (0..V)
        .map(|j| {
            (0..V)
                .filter_map(|a| {
                    let z = &join.upper_vector_to_lorentz[a][j];
                    let y = Q {
                        real: z.re,
                        imaginary: z.im,
                    };
                    (!y.is_zero()).then_some((a, y))
                })
                .collect()
        })
        .collect()
}

#[derive(Clone)]
pub(crate) struct OrdinaryWeylRoute {
    pub(crate) added_momentum: [u8; 2],
    pub(crate) target_ordinal: usize,
    pub(crate) derivative: usize,
    pub(crate) value: Q,
}

// Use the opposite orientation from the Cartesian pilot. Both scalar
// momenta are now individual positive B5 labels, not dense linear forms.
pub(crate) fn highest_ordinary_weyl_routes() -> ([Vec<OrdinaryWeylRoute>; 2], Vec<[Q; V]>) {
    let (mut x, mut y) = directions();
    x[1] = q(-1);
    y[3] = q(-1).times_i();
    assert!(
        scalar(&x, &x, true).is_zero()
            && scalar(&x, &y, true).is_zero()
            && scalar(&y, &y, true).is_zero()
    );
    let spinor = sparse_spinor_columns(true);
    let vector = vector_columns();
    let (momentum, bad) = cartesian_momentum_join(&spinor);
    assert_eq!(bad, 0);
    let lin = |u: &[Q; V], j: usize| {
        let mut s = Q::zero();
        for a in 0..V {
            s.add_assign(&u[a].multiply(&momentum[a][j]));
        }
        s
    };
    let sx = lin(&x, 0);
    let sy = lin(&y, 2);
    assert!(!sx.is_zero() && !sy.is_zero());
    assert!((0..V).all(|j| (j == 0 || lin(&x, j).is_zero()) && (j == 2 || lin(&y, j).is_zero())));
    let coeff = [
        sy.multiply(&sy),
        sx.multiply(&sy).scaled(&r(-2)),
        sx.multiply(&sx),
    ];
    let shifts = [[2, 2], [0, 2], [0, 0]];
    let r = three_pulls(&x, &y);
    let states = vector_spinor_target_basis_states();
    let ordinary = pull_abstract(&r, &states, &spinor, &vector);
    let reciprocal = pull_abstract(
        &r,
        &vector_spinor_target_dual_basis_states(),
        &spinor,
        &vector,
    );
    assert_eq!(gram_check(&states, &ordinary, &reciprocal), 3 * S * 320);
    let merge = |branches: [Vec<(usize, usize, Q)>; 3]| {
        let mut out = Vec::new();
        for (k, terms) in branches.into_iter().enumerate() {
            for (target_ordinal, derivative, z) in terms {
                let w = std::array::from_fn(|a| {
                    let d = if derivative & (1 << (4 - a)) == 0 {
                        1_i8
                    } else {
                        -1
                    };
                    let momentum = shifts[k].iter().filter(|&&j| j == 2 * a).count() as i8 * 2;
                    states[target_ordinal].doubled_weight[a] + d + momentum
                });
                assert_eq!(
                    w,
                    [4, 4, 0, 0, 0],
                    "Weyl route has the wrong total B5 weight"
                );
                out.push(OrdinaryWeylRoute {
                    added_momentum: shifts[k].map(|j| j as u8),
                    target_ordinal,
                    derivative,
                    value: coeff[k].multiply(&z),
                });
            }
        }
        out
    };
    ([merge(ordinary), merge(reciprocal)], momentum)
}

#[test]
fn ordinary_weyl_highest_routes_have_pinned_weight_and_central_shifts() {
    let ([a, b], m) = highest_ordinary_weyl_routes();
    let states = vector_spinor_target_basis_states();
    assert!(!a.is_empty() && !b.is_empty());
    let encode =
        |rows: &[OrdinaryWeylRoute]| {
            rows.iter().map(|t|serde_json::json!({
        "added_momentum":t.added_momentum,"ordinal":t.target_ordinal,"D":t.derivative,
        "coefficient":pack(&t.value),
        "target_PBW":states[t.target_ordinal].pbw_word_simple_roots,
    })).collect::<Vec<_>>()
        };
    let depth = b
        .iter()
        .map(|t| states[t.target_ordinal].pbw_word_simple_roots.len())
        .max()
        .unwrap();
    eprintln!(
        "highest ordinary Weyl: {} routes, max depth {depth}",
        b.len()
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_ORDINARY_WEYL_HIGHEST_PLAN") {
        std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-ordinary-weyl-b5-highest-route-v1","doubled_weight":[4,4,0,0,0],
            "matched_cartesian_p_in_primal":m.into_iter().map(|r|r.map(|z|pack(&z))).collect::<Vec<_>>(),
            "ordinary_route":encode(&a),"adjoint_reciprocal_route":encode(&b),
            "largest_PBW_word_length":depth,"scale_compensator_cancels":true,
        })).unwrap()).unwrap();
    }
}

#[test]
fn ordinary_weyl_highest_null_slice_certifies_a_word_schedule_for_all_77_sources() {
    use crate::eleven_dimensional_second_momentum_full_inventory::{
        MomentumPath, full_column_specs,
    };
    use crate::eleven_dimensional_second_momentum_remaining_recouplings::{
        corrected_10001_reciprocal_paths, verify_cached,
    };
    let report = verify_cached();
    assert!(report.passed);
    let mut channel_plans = BTreeMap::new();
    for c in &report.channels {
        assert!(c.passed && c.exact_chevalley_equivariance_verified);
        let mut weights = BTreeMap::new();
        for t in &c.reciprocal_terms {
            if t.primitive_coefficient != 0 {
                let v = weights
                    .entry(t.intermediate_pbw_word_simple_roots.clone())
                    .or_insert(0_i64);
                if t.momentum_pair == [0, 0] {
                    *v += t.primitive_coefficient;
                }
            }
        }
        let keep = weights
            .iter()
            .enumerate()
            .filter(|(_, (_, z))| **z != 0)
            .map(|(i, (w, z))| serde_json::json!({"word_ordinal":i,"roots":w,"coefficient":z}))
            .collect::<Vec<_>>();
        channel_plans.insert(
            c.intermediate_dynkin_label.clone(),
            (weights.len(), keep, c.certificate_sha256.clone()),
        );
    }
    for (key, (_, terms, sha)) in ["10001.trace", "10001.stt"]
        .into_iter()
        .zip(corrected_10001_reciprocal_paths())
    {
        let mut weights = BTreeMap::new();
        for t in terms {
            let v = weights
                .entry(t.intermediate_pbw_word_simple_roots.clone())
                .or_insert(0_i64);
            if t.momentum_pair == [0, 0] {
                *v += t.primitive_coefficient;
            }
        }
        let keep = weights
            .iter()
            .enumerate()
            .filter(|(_, (_, z))| **z != 0)
            .map(|(i, (w, z))| serde_json::json!({"word_ordinal":i,"roots":w,"coefficient":z}))
            .collect::<Vec<_>>();
        channel_plans.insert(key.to_string(), (weights.len(), keep, sha.clone()));
    }
    let mut total = 0;
    let mut active = 0;
    let mut silent = Vec::new();
    let mut schedule = Vec::new();
    for c in full_column_specs() {
        let key = if c.intermediate_dynkin_label == "10001" {
            match c.momentum_path {
                MomentumPath::Trace => "10001.trace",
                MomentumPath::SymmetricTraceless => "10001.stt",
                _ => panic!("bad 10001 path"),
            }
        } else {
            c.intermediate_dynkin_label.as_str()
        };
        let (n, v, sha) = &channel_plans[key];
        total += n;
        active += v.len();
        if v.is_empty() {
            silent.push(c.global_ordinal);
        }
        schedule.push(
            serde_json::json!({"global_ordinal":c.global_ordinal,"channel":key,
            "authored_word_count":n,"retained_word_count":v.len(),"recoupling_sha256":sha}),
        );
    }
    assert_eq!(schedule.len(), 77);
    assert!(active < total && active > 0);
    eprintln!(
        "ordinary Weyl highest-null reciprocal word count: {active}/{total}; silent columns {silent:?}"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_ORDINARY_WEYL_P0_SCHEDULE") {
        std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-ordinary-weyl-highest-null-source-schedule-v2-corrected-10001",
            "momentum_pair_retained":[0,0],
            "highest_source_capture_word_total":total,
            "retained_capture_words":active,"zero_on_this_slice_columns":silent,
            "columns":schedule,
            "channel_plans":channel_plans.into_iter().map(|(k,(n,words,sha))|
                (k,serde_json::json!({"full_count":n,"words":words,"recoupling_sha256":sha})))
                .collect::<BTreeMap<_,_>>(),
            "scope":"Exact word selection at pure p0. Rank loss at this null chart is not a global identity."
        })).unwrap()).unwrap();
    }
}

fn metric_bilinear(a: &[Q; V], b: &[Q; V], frame: &BTreeMap<usize, Q>) -> Q {
    let mut out = Q::zero();
    for (&j, c) in frame {
        let u = j / V;
        let v = j % V;
        let mut w = a[u].multiply(&b[v]);
        w.add_assign(&b[u].multiply(&a[v]));
        out.add_assign(&w.multiply(c).scaled(&r(-lorentz_sign(v))));
    }
    out
}

fn three_pulls(x: &[Q; V], y: &[Q; V]) -> [Vec<Q>; 3] {
    let field = eq25_dh_to_bosonic_frame_operator();
    let targets = [(x, x), (x, y), (y, y)];
    targets.map(|(a, b)| {
        field
            .columns
            .iter()
            .map(|col| {
                let frame = col.iter().map(|c| (c.row, c.coefficient.clone())).collect();
                metric_bilinear(a, b, &frame)
            })
            .collect()
    })
}

fn curvature(p: &[Q; V], x: &[Q; V], y: &[Q; V], h: &[Q; 3]) -> Q {
    let a = scalar(p, x, false);
    let b = scalar(p, y, false);
    let mut z = a.multiply(&a).multiply(&h[2]);
    z.add_assign(&a.multiply(&b).multiply(&h[1]).scaled(&r(-2)));
    z.add_assign(&b.multiply(&b).multiply(&h[0]));
    z
}

fn pack(v: &Q) -> [i64; 4] {
    [
        *v.real.numer(),
        *v.real.denom(),
        *v.imaginary.numer(),
        *v.imaginary.denom(),
    ]
}

#[test]
#[ignore = "export exact ordinary metric conformal coordinate at pure p0"]
fn ordinary_metric_null_conformal_coordinate_route() {
    let ([ordinary, reciprocal], momentum) = {
        let v: [Q; V] = std::array::from_fn(|i| q(i64::from(i == 10)));
        let (s, w, momentum) = ordinary_curvature_primal_charts();
        assert!(momentum[10][0].is_zero());
        assert_eq!(scalar(&v, &v, true), q(1));
        let rows = three_pulls(&v, &v);
        let basis = vector_spinor_target_basis_states();
        let dual = vector_spinor_target_dual_basis_states();
        let primal = pull_abstract(&rows, &basis, &s, &w);
        let adjoint = pull_abstract(&rows, &dual, &s, &w);
        assert_eq!(gram_check(&basis, &primal, &adjoint), 3 * S * 320);
        ([primal[0].clone(), adjoint[0].clone()], momentum)
    };
    let basis = vector_spinor_target_basis_states();
    assert!(!ordinary.is_empty() && !reciprocal.is_empty());
    for &(o, d, _) in &reciprocal {
        let total: [i8; 5] = std::array::from_fn(|i| {
            basis[o].doubled_weight[i] + if d & (1 << (4-i)) == 0 { 1 } else { -1 }
        });
        assert_eq!(total, [0; 5]);
    }
    let out=std::env::var_os("ADYNKRA_FK_ORDINARY_NULL_SCALE_ROUTE").unwrap();
    let routes=reciprocal.into_iter().map(|(o,d,c)|serde_json::json!({
        "target_ordinal":o,"D":d,"coefficient":pack(&c),"word":basis[o].pbw_word_simple_roots,
    })).collect::<Vec<_>>();
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-literal-h1010-null-conformal-coordinate-v1",
        "metric_coordinate":[10,10],
        "ordinary_metric_scale_coefficient":-2,
        "null_momentum_cartesian":momentum.iter().map(|x|pack(&x[0])).collect::<Vec<_>>(),
        "frame_routes":routes,
        "meaning":"If Weyl(h_H)=0, this transverse unit diagonal is precisely the conformal scalar in h_H. Set Psi=h1010/2 to remove it."
    })).unwrap()).unwrap();
}

fn pure_weyl_dimension() {
    let rho = [9_i64, 7, 5, 3, 1];
    let shifted = [13_i64, 11, 5, 3, 1];
    let mut dim = r(1);
    for i in 0..5 {
        dim *= rr(shifted[i], rho[i]);
        for j in i + 1..5 {
            dim *= rr(shifted[i] - shifted[j], rho[i] - rho[j]);
            dim *= rr(shifted[i] + shifted[j], rho[i] + rho[j]);
        }
    }
    assert_eq!(dim, r(1144));
}

fn gram_check(
    states: &[VectorSpinorTargetBasisState],
    primal: &[Vec<(usize, usize, Q)>; 3],
    reciprocal: &[Vec<(usize, usize, Q)>; 3],
) -> usize {
    let maps = states
        .iter()
        .map(|b| {
            b.raw_terms
                .iter()
                .map(|t| {
                    (
                        (t.vector_weight_index, t.spinor_weight_index),
                        rr(t.numerator, t.denominator),
                    )
                })
                .collect::<BTreeMap<_, _>>()
        })
        .collect::<Vec<_>>();
    let mut gram = vec![Vec::new(); states.len()];
    for (i, a) in states.iter().enumerate() {
        for (j, b) in states
            .iter()
            .enumerate()
            .filter(|(_, b)| a.doubled_weight == b.doubled_weight)
        {
            let v = maps[i]
                .iter()
                .filter_map(|(k, x)| {
                    maps[j]
                        .get(k)
                        .map(|y| *x * *y * r(if k.0 == 10 { 2 } else { 1 }))
                })
                .sum::<Ratio<i64>>();
            if v != r(0) {
                gram[i].push((j, v));
            }
        }
    }
    let mut n = 0;
    for (p, r0) in primal.iter().zip(reciprocal) {
        let ordinary = p
            .iter()
            .map(|(i, d, z)| ((*i, *d), z))
            .collect::<BTreeMap<_, _>>();
        let dual = r0
            .iter()
            .map(|(i, d, z)| ((*i, *d), z))
            .collect::<BTreeMap<_, _>>();
        for (i, row) in gram.iter().enumerate() {
            for d in 0..S {
                let mut lhs = Q::zero();
                for &(j, v) in row {
                    if let Some(y) = dual.get(&(j, d)) {
                        lhs.add_assign(&y.scaled(&v));
                    }
                }
                assert_eq!(&lhs, ordinary.get(&(i, d)).copied().unwrap_or(&Q::zero()));
                n += 1;
            }
        }
    }
    n
}

fn pull_abstract(
    rows: &[Vec<Q>; 3],
    states: &[VectorSpinorTargetBasisState],
    spinor: &[Vec<(usize, Q)>],
    vector: &[Vec<(usize, Q)>],
) -> [Vec<(usize, usize, Q)>; 3] {
    rows.each_ref().map(|row| {
        let mut out = Vec::new();
        for state in states {
            for d in 0..S {
                let mut z = Q::zero();
                for t in &state.raw_terms {
                    let c = rr(t.numerator, t.denominator);
                    for (a, v) in &vector[t.vector_weight_index] {
                        for (s, h) in &spinor[t.spinor_weight_index] {
                            for (b, f) in &spinor[d] {
                                let at = dh_index(*b, *s, *a);
                                if !row[at].is_zero() {
                                    z.add_assign(
                                        &row[at].multiply(&v.multiply(h).multiply(f)).scaled(&c),
                                    );
                                }
                            }
                        }
                    }
                }
                if !z.is_zero() {
                    out.push((state.ordinal, d, z));
                }
            }
        }
        out
    })
}

#[test]
fn literal_eq25_ordinary_weyl_row_is_scale_free_and_routes_both_target_charts() {
    let (x, y) = directions();
    pure_weyl_dimension();
    let rows = three_pulls(&x, &y);
    assert!(rows.iter().all(|r| r.iter().any(|z| !z.is_zero())));
    let test_momenta = (0..V)
        .map(|a| std::array::from_fn(|i| q(i64::from(i == a))))
        .chain([std::array::from_fn(|i| q(i as i64 - 3))])
        .collect::<Vec<[Q; V]>>();
    let reference = test_momenta[0].clone();
    let diag = apply_eq25_bosonic_frame(&Eq25BosonicFrameInput {
        d_h: BTreeMap::new(),
        scalar_compensator: q(1),
        lorentz_compensator: BTreeMap::new(),
    });
    let trace = [
        metric_bilinear(&x, &x, &diag),
        metric_bilinear(&x, &y, &diag),
        metric_bilinear(&y, &y, &diag),
    ];
    assert!(trace.iter().all(Q::is_zero));
    for i in 0..55 {
        let pair = masks_of_degree(2)[i];
        let frame = apply_eq25_bosonic_frame(&Eq25BosonicFrameInput {
            d_h: BTreeMap::new(),
            scalar_compensator: q(0),
            lorentz_compensator: BTreeMap::from([(pair, q(1))]),
        });
        assert!(metric_bilinear(&x, &x, &frame).is_zero());
        assert!(metric_bilinear(&x, &y, &frame).is_zero());
        assert!(metric_bilinear(&y, &y, &frame).is_zero());
    }
    for p in &test_momenta {
        let px = scalar(p, &x, false);
        let py = scalar(p, &y, false);
        for j in 0..V {
            let expected_gradient = [
                px.multiply(&x[j]).scaled(&r(2)),
                {
                    let mut m = px.multiply(&y[j]);
                    m.add_assign(&py.multiply(&x[j]));
                    m
                },
                py.multiply(&y[j]).scaled(&r(2)),
            ];
            assert!(curvature(p, &x, &y, &expected_gradient).is_zero());
        }
    }
    let mut direct_positive = None;
    for c in 0..DH_DIMENSION {
        if rows[2][c].is_zero() {
            continue;
        }
        let h = apply_eq25_bosonic_frame(&Eq25BosonicFrameInput {
            d_h: BTreeMap::from([(c, q(1))]),
            scalar_compensator: q(137),
            lorentz_compensator: BTreeMap::new(),
        });
        let z = metric_bilinear(&y, &y, &h);
        assert_eq!(
            z,
            curvature(
                &reference,
                &x,
                &y,
                &[rows[0][c].clone(), rows[1][c].clone(), rows[2][c].clone()]
            )
        );
        assert!(!z.is_zero());
        direct_positive = Some((c, pack(&z)));
        break;
    }
    assert!(direct_positive.is_some());
    let join = cached_b5_majorana_target_join();
    let c = real_charge();
    // Matched lower = C * primal Majorana, in BOTH spinor slots.
    // The momentum factors are kept in the physical Cartesian chart.
    let spinor = (0..S)
        .map(|j| {
            (0..S)
                .filter_map(|a| {
                    let mut z = Q::zero();
                    for b in 0..S {
                        if c[a][b] != 0 {
                            let y = &join.spinor_to_majorana[b][j];
                            z.add_assign(
                                &Q {
                                    real: y.re,
                                    imaginary: y.im,
                                }
                                .scaled(&r(i64::from(c[a][b]))),
                            );
                        }
                    }
                    (!z.is_zero()).then_some((a, z))
                })
                .collect()
        })
        .collect::<Vec<_>>();
    let vector = (0..V)
        .map(|j| {
            (0..V)
                .filter_map(|a| {
                    let z = &join.upper_vector_to_lorentz[a][j];
                    let y = Q {
                        real: z.re,
                        imaginary: z.im,
                    };
                    (!y.is_zero()).then_some((a, y))
                })
                .collect()
        })
        .collect::<Vec<_>>();
    let states = vector_spinor_target_basis_states();
    let ordinary = pull_abstract(&rows, &states, &spinor, &vector);
    let reciprocal = pull_abstract(
        &rows,
        &vector_spinor_target_dual_basis_states(),
        &spinor,
        &vector,
    );
    assert!(ordinary.iter().all(|r| !r.is_empty()));
    assert!(reciprocal.iter().all(|r| !r.is_empty()));
    let gram_checks = gram_check(&states, &ordinary, &reciprocal);
    assert_eq!(gram_checks, 3 * 320 * 32);
    if let Some(out) = std::env::var_os("ADYNKRA_FK_ORDINARY_WEYL_ROUTE") {
        let packed = |r: [Vec<(usize, usize, Q)>; 3]| {
            r.map(|v| {
                v.into_iter()
                    .map(|(o, f, z)| serde_json::json!([o, f, pack(&z)]))
                    .collect::<Vec<_>>()
            })
        };
        std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-literal-eq25-ordinary-weyl-cartesian-route-v1",
            "source_chart":"matched lower spinors, exact pullback C*J in both slots",
            "x":x.map(|z|pack(&z)),"y":y.map(|z|pack(&z)),
            "momentum_coefficient_order":["p(y)^2","-2*p(x)*p(y)","p(x)^2"],
            "metric_bilinear_order":["xx","xy","yy"],"pure_weyl_target_dimension":1144,
            "cartesian_DH_nonzero_counts":rows.each_ref().map(|r|r.iter().filter(|z|!z.is_zero()).count()),
            "direct_timelike_PBW_unit_canary":direct_positive,
            "metric_vector_gauge_canaries":test_momenta.len()*V,"lorentz_scale_compensators":56,
            "metric_dual_gram_join_cells":gram_checks,
            "ordinary_target_routes":packed(ordinary),"reciprocal_target_routes":packed(reciprocal),
            "scope":"Actual ordinary Riemann component only; no X5 added. Momentum remains Cartesian. No A-column transport or rank reported."
        })).unwrap()).unwrap();
    }
}
