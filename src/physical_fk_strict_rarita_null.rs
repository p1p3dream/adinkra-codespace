//! Build actual Rarita curl test rows at the pinned B5 null momentum.
//! This consumes the complete literal strict potential (not just its curl).
use super::*;
use crate::eleven_dimensional_b5_majorana_target_join::exact_target_join;
use crate::eleven_dimensional_bridge::vector_spinor_target_dual_basis_states;
use crate::eleven_dimensional_physical_curvature::physical_weyl_eq25_readout::ordinary_curvature_primal_charts;
use rustc_hash::FxHashMap;

fn add<K: std::hash::Hash + Eq + Copy>(x: &mut FxHashMap<K, ExactQi>, k: K, z: ExactQi) {
    if z.is_zero() {
        return;
    }
    let y = x.entry(k).or_insert_with(ExactQi::zero);
    y.add_assign(&z);
    if y.is_zero() {
        x.remove(&k);
    }
}

fn fast_projection(mask: usize, d: usize) -> SpinForm {
    let row = form_layout(3).mask_to_index[mask].unwrap();
    let v = SpinForm::from([(row * S + d, ExactQi::one())]);
    let fund = charge_transport(&v, -1);
    let t2 = act::<false>(&act::<false>(&fund, 3), 2);
    let mut a = scale(t2.clone(), rr(-15, 540));
    axpy(&mut a, &act::<true>(&act::<false>(&t2, 1), 0), rr(1, 540));
    // The two scalar multipliers of T^2 are independently read off by
    // applying the actual band projectors to the same raw input.
    if (mask + d) % 17 == 0 {
        assert_eq!(
            a,
            split_lower_spinor_three_form_potential(&v).gravitino_potential
        );
    }
    a
}

type ProbeProjection = Vec<Vec<(usize, [ExactQi; 4])>>;

#[test]
#[ignore = "export all scale four-form rows on the pinned null fibre"]
fn export_ordinary_null_scale_fourform_rows() {
    let wire =
        std::fs::read(std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN").unwrap()).unwrap();
    let plan = StrictTypedA3Plan::from_bytes(&wire).unwrap();
    let (sp, _, p) = ordinary_curvature_primal_charts();
    assert_eq!(p[0][0], ExactQi::from_rational(1, 2));
    assert_eq!(p[1][0], ExactQi::from_rational(-1, 2));
    assert!((2..V).all(|j| p[j][0].is_zero()));
    let tab = crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    let mut deriv = vec![Vec::new(); S];
    for (j, column) in sp.iter().enumerate() {
        for (i, z) in column {
            deriv[*i].push((j, z.clone()));
        }
    }
    let mut terms = FxHashMap::<(usize, u32), ExactQi>::default();
    for t in plan.terms.iter().filter(|t| t.kind == 2) {
        let mask = usize::from(form_layout(3).index_to_mask[t.output]);
        if mask & 3 == 3 {
            continue;
        }
        // Ordinary wedge by p is equivalent to restricting the potential
        // to ker p. The basis is e0+e1 and the nine transverse axes.
        let row = if mask & 2 == 0 { mask } else { mask ^ 3 };
        for s in 0..S {
            let (g, sign) = plan.gamma_c[t.k][s];
            for (a, x) in &deriv[g] {
                for (b, y) in &deriv[s] {
                    let z = x
                        .multiply(y)
                        .times_i()
                        .scaled(&rr(11 * sign * t.coefficient, 2));
                    if a != b {
                        add(
                            &mut terms,
                            (row, (1u32 << a) | (1u32 << b)),
                            z.scaled(&r(if a < b { 1 } else { -1 })),
                        );
                    }
                    let br = tab[0][*a][*b];
                    add(
                        &mut terms,
                        (row, 0),
                        z.multiply(&ExactQi {
                            real: br.re / 2,
                            imaginary: br.im / 2,
                        }),
                    );
                }
            }
        }
    }
    let mut terms = terms
        .into_iter()
        .map(|((mask, w), z)| {
            assert!(w == 0 || w.count_ones() == 2);
            if mask & 3 == 0 {
                assert!(w & 0xffff != 0 && w >> 16 != 0);
            }
            [
                i64::try_from(mask).unwrap(),
                if w == 0 {
                    -1
                } else {
                    i64::from(w.trailing_zeros())
                },
                if w == 0 {
                    -1
                } else {
                    i64::from(31 - w.leading_zeros())
                },
                *z.real.numer(),
                *z.real.denom(),
                *z.imaginary.numer(),
                *z.imaginary.denom(),
            ]
        })
        .collect::<Vec<_>>();
    terms.sort_unstable();
    assert_eq!(
        terms
            .iter()
            .map(|w| w[0])
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        120
    );
    let out = std::env::var_os("ADYNKRA_FK_NULL_SCALE_G4_ROWS").unwrap();
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-literal-ordinary-null-scale-entire-G4-rows-v1",
        "strict_A3_plan_sha256":PLAN_SHA256,
        "row_format":["potential_on_ker_p_mask","first_D_or_minus_one","second_D_or_minus_one","real_num","real_den","imag_num","imag_den"],
        "terms":terms,
        "scope":"All 120 independent scale-only ordinary four-form rows, with 84 strictly transverse rows consisting only of active times radical coefficients."
    })).unwrap()).unwrap();
}

#[test]
#[ignore = "exact identity of the first spacelike ordinary Rarita covector"]
fn export_ordinary_spacelike_rarita_covector() {
    let join = exact_target_join();
    let gamma = gamma_columns();
    let out = std::env::var_os("ADYNKRA_FK_SPACELIKE_RARITA_COVECTOR").unwrap();
    let encode = |z: &num_complex::Complex<num_rational::Ratio<i64>>| {
        [*z.re.numer(), *z.re.denom(), *z.im.numer(), *z.im.denom()]
    };
    let first = &join.majorana_to_spinor[0];
    let mut product = vec![ExactQi::zero(); S];
    for j in 0..S {
        let (k, f) = gamma[1][j];
        for (a, z) in join.spinor_to_majorana[j].iter().enumerate() {
            let c = first[k] * z;
            product[a].add_assign(&ExactQi {
                real: c.re * r(f),
                imaginary: c.im * r(f),
            });
        }
    }
    assert!(product[..16].iter().all(ExactQi::is_zero));
    assert!(product[16..].iter().any(|z| !z.is_zero()));
    std::fs::write(
        out,
        serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-ordinary-spacelike-first-Rarita-probe-coordinates-v1",
            "reference_cartesian_covector":[0,-1,0,0,0,0,0,0,0,0,0],
            "probe_vector_axis":10,
            "probe_spinor_weight_ordinal":0,
            "spinor_covector_in_Majorana":first.iter().map(encode).collect::<Vec<_>>(),
            "Gamma1_maps_test_covector_to_opposite_B5_boost_block":true,
            "gamma_columns":gamma.to_vec(),
            "strict_A3_plan_sha256":PLAN_SHA256,
        }))
        .unwrap(),
    )
    .unwrap();
}

fn spacelike() -> bool {
    std::env::var_os("ADYNKRA_FK_STRICT_RARITA_SPACELIKE").is_some_and(|v| v == "1")
}

fn closed_probe_projection(space: bool) -> (ProbeProjection, usize) {
    let join = exact_target_join();
    let ul = [0, 16].map(|a| {
        join.majorana_to_spinor[a]
            .iter()
            .map(|z| ExactQi {
                real: z.re,
                imaginary: z.im,
            })
            .collect::<Vec<_>>()
    });
    // In the null chart the two vector covectors used are e10 and
    // e0+e1. Both vanish on the ordinary momentum gradient.
    let mut projected = vec![Vec::<(usize, [ExactQi; 4])>::new(); 165];
    let size = form_layout(3).index_to_mask.len();
    let mut matrix_cells = 0;
    for i in 0..size {
        let mask = usize::from(form_layout(3).index_to_mask[i]);
        // Since p^G4 has already been checked on the complete candidate,
        // use the exact closed-potential chart: A_1ij=-A_0ij, A_ijk=0
        // for distinct spatial transverse i,j,k. Keep A_01i as well.
        // For p=-e^1 all closed components contain axis 1 instead.
        if mask & (if space { 2 } else { 1 }) == 0 {
            continue;
        }
        for d in 0..S {
            let mut a = fast_projection(mask, d);
            if !space && mask & 2 == 0 {
                axpy(&mut a, &fast_projection(mask ^ 3, d), r(-1));
            }
            let mut t: [ExactQi; 4] = std::array::from_fn(|_| ExactQi::zero());
            for (k, z) in a {
                let v = form_layout(1).index_to_mask[k / S].trailing_zeros();
                let s = k % S;
                let band = match v {
                    10 => 0,
                    0 | 1 if !space => 2,
                    0 if space => 2,
                    _ => continue,
                };
                for j in 0..2 {
                    t[band + j].add_assign(&z.multiply(&ul[j][s]));
                }
            }
            if t.iter().any(|x| !x.is_zero()) {
                projected[i].push((d, t));
                matrix_cells += 1;
            }
        }
    }
    (projected, matrix_cells)
}

#[test]
#[ignore = "exact independent scale leg for the four ordinary null Rarita covectors"]
fn compile_ordinary_null_rarita_scale_routes() {
    let space = spacelike();
    let wire =
        std::fs::read(std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN").unwrap()).unwrap();
    let plan = StrictTypedA3Plan::from_bytes(&wire).unwrap();
    let (sp, _, p) = ordinary_curvature_primal_charts();
    assert_eq!(p[0][0], ExactQi::from_rational(1, 2));
    assert_eq!(p[1][0], ExactQi::from_rational(-1, 2));
    assert!((2..V).all(|j| p[j][0].is_zero()));
    if space {
        assert_eq!(p[0][1], ExactQi::from_rational(-1, 2));
        assert_eq!(p[1][1], ExactQi::from_rational(-1, 2));
        assert!((2..V).all(|j| p[j][1].is_zero()));
    }
    let (projected, matrix_cells) = closed_probe_projection(space);
    let mut deriv = vec![Vec::new(); S];
    for (j, col) in sp.iter().enumerate() {
        for (i, z) in col {
            deriv[*i].push((j, z.clone()));
        }
    }
    let mut rows: [FxHashMap<u32, ExactQi>; 4] = std::array::from_fn(|_| FxHashMap::default());
    let mut active = 0;
    for t in plan.terms.iter().filter(|t| t.kind == 2) {
        if projected[t.output].is_empty() {
            continue;
        }
        active += 1;
        for s in 0..S {
            let (g, cg) = plan.gamma_c[t.k][s];
            for (j, w) in &projected[t.output] {
                // threeform() emits (11i/2) c (Gamma C)_{gs}
                // D_g D_s Psi_metric.  Projection contracts the third
                // letter D_j on the left. Keep the order, including
                // repeated letters, for independent literal evaluation.
                for &(a, ref az) in &deriv[*j] {
                    for &(b, ref bz) in &deriv[g] {
                        for &(c, ref cz) in &deriv[s] {
                            let v = az
                                .multiply(bz)
                                .multiply(cz)
                                .scaled(&rr(11 * cg * t.coefficient, 2))
                                .times_i();
                            let code = (((a + 1) << 12) | ((b + 1) << 6) | (c + 1)) as u32;
                            for (m, z) in w.iter().enumerate() {
                                add(&mut rows[m], code, z.multiply(&v));
                            }
                        }
                    }
                }
            }
        }
    }
    let rows = rows.map(|r| {
        let mut r = r
            .into_iter()
            .map(|(word, z)| {
                [
                    i64::from(word),
                    *z.real.numer(),
                    *z.real.denom(),
                    *z.imaginary.numer(),
                    *z.imaginary.denom(),
                ]
            })
            .collect::<Vec<_>>();
        r.sort_unstable();
        r
    });
    let out = std::env::var_os("ADYNKRA_FK_STRICT_NULL_RARITA_SCALE_JSON").unwrap();
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-literal-strict-Rarita-null-independent-scale-v1",
        "strict_A3_plan_sha256":PLAN_SHA256,
        "scale_factor":"11i/2 relative to the legacy scalar",
        "ordered_word_format":"Each successive derivative is appended into a low six-bit slot as index plus one; rightmost acts first.",
        "raw_projection_rows_checked":matrix_cells,
        "scale_template_rows_used":active,
        "chart_B5_p1":usize::from(space),
        "probes":rows,
        "scope":"Independent metric scalar. Closed-potential reduction is valid only after the ordinary G4 descent gate."
    })).unwrap()).unwrap();
}

#[test]
#[ignore = "four actual strict Rarita curl covectors over a fixed null fibre"]
fn compile_ordinary_null_rarita_probe_routes() {
    let space = spacelike();
    let wire =
        std::fs::read(std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN").unwrap()).unwrap();
    let plan = StrictTypedA3Plan::from_bytes(&wire).unwrap();
    let out = std::path::PathBuf::from(
        std::env::var_os("ADYNKRA_FK_STRICT_NULL_RARITA_PLAN_DIR").unwrap(),
    );
    let (sp, vec, p) = ordinary_curvature_primal_charts();
    assert_eq!(p[0][0], ExactQi::from_rational(1, 2));
    assert_eq!(p[1][0], ExactQi::from_rational(-1, 2));
    assert!((2..V).all(|j| p[j][0].is_zero()));
    if space {
        assert_eq!(p[0][1], ExactQi::from_rational(-1, 2));
        assert_eq!(p[1][1], ExactQi::from_rational(-1, 2));
        assert!((2..V).all(|j| p[j][1].is_zero()));
    }
    let (projected, matrix_cells) = closed_probe_projection(space);
    #[derive(Clone, Copy, Hash, PartialEq, Eq)]
    struct Raw {
        v: u8,
        s: u8,
        word: [u8; 4],
        len: u8,
    }
    let mut raws: [FxHashMap<Raw, ExactQi>; 4] = std::array::from_fn(|_| FxHashMap::default());
    for t in &plan.terms {
        if t.kind == 2
            || (t.kind == 1 && (t.axis > 1 || space && t.axis != 1))
            || projected[t.output].is_empty()
        {
            continue;
        }
        for sf in 0..S {
            let (f, cf) = plan.gamma_c[t.l][sf];
            for (d, weights) in &projected[t.output] {
                let v = t.vector as u8;
                let s = sf as u8;
                for (i, z) in weights.iter().enumerate() {
                    if z.is_zero() {
                        continue;
                    }
                    if t.kind == 1 {
                        let momentum_twice = if space {
                            -2
                        } else if t.axis == 0 {
                            1
                        } else {
                            -1
                        };
                        let factor = rr(cf * t.coefficient * momentum_twice, 4);
                        add(
                            &mut raws[i],
                            Raw {
                                v,
                                s,
                                word: [*d as u8, f as u8, 0, 0],
                                len: 2,
                            },
                            z.scaled(&factor).times_i(),
                        );
                    } else {
                        for e in 0..S {
                            let (g, cg) = plan.gamma_c[t.k][e];
                            add(
                                &mut raws[i],
                                Raw {
                                    v,
                                    s,
                                    word: [*d as u8, g as u8, e as u8, f as u8],
                                    len: 4,
                                },
                                z.scaled(&r(cf * cg * t.coefficient)),
                            );
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "strict null Rarita raw counts {:?}",
        raws.each_ref().map(|r| r.len())
    );
    let states = vector_spinor_target_dual_basis_states();
    let mut frame = vec![Vec::new(); V * S];
    for (ord, h) in states.iter().enumerate() {
        for a in &h.raw_terms {
            for (v, c) in &vec[a.vector_weight_index] {
                for (d, e) in &sp[a.spinor_weight_index] {
                    frame[*v * S + *d]
                        .push((ord, c.multiply(e).scaled(&rr(a.numerator, a.denominator))));
                }
            }
        }
    }
    let mut deriv = vec![Vec::new(); S];
    for (j, col) in sp.iter().enumerate() {
        for (i, z) in col {
            deriv[*i].push((j, z.clone()));
        }
    }
    // Once the local chart is fixed all three transforms have a small
    // common denominator. Normalize the four-letter Clifford words before
    // joining to the 320 target. Avoid tens of millions of rational gcds.
    #[derive(Clone, Copy, Default, PartialEq, Eq)]
    struct Gi(i128, i128);
    impl Gi {
        fn mul(self, b: Self) -> Self {
            Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
        }
        fn scale(self, n: i128) -> Self {
            Self(n * self.0, n * self.1)
        }
        fn put<K: std::hash::Hash + Eq + Copy>(self, out: &mut FxHashMap<K, Self>, k: K) {
            if self == Self(0, 0) {
                return;
            }
            let x = out.entry(k).or_default();
            *x = Self(x.0 + self.0, x.1 + self.1);
            if *x == Self(0, 0) {
                out.remove(&k);
            }
        }
    }
    fn gcd(mut a: i128, mut b: i128) -> i128 {
        while b != 0 {
            let t = a % b;
            a = b;
            b = t;
        }
        a.abs()
    }
    fn den<'a>(z: impl Iterator<Item = &'a ExactQi>) -> i128 {
        z.flat_map(|q| {
            [
                i128::from(*q.real.denom()),
                i128::from(*q.imaginary.denom()),
            ]
        })
        .fold(1, |a, b| a / gcd(a, b) * b)
    }
    fn lift(z: &ExactQi, d: i128) -> Gi {
        assert_eq!(d % i128::from(*z.real.denom()), 0);
        assert_eq!(d % i128::from(*z.imaginary.denom()), 0);
        Gi(
            i128::from(*z.real.numer()) * (d / i128::from(*z.real.denom())),
            i128::from(*z.imaginary.numer()) * (d / i128::from(*z.imaginary.denom())),
        )
    }
    let raw_den = den(raws.iter().flat_map(|r| r.values()));
    let fr_den = den(frame.iter().flatten().map(|r| &r.1));
    let d_den = den(deriv.iter().flatten().map(|r| &r.1));
    let common = raw_den * fr_den * d_den.pow(4);
    assert!(common > 0 && common < i64::MAX as i128);
    let frame = frame
        .iter()
        .map(|w| {
            w.iter()
                .map(|(o, z)| (*o, lift(z, fr_den)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let deriv = deriv
        .iter()
        .map(|w| {
            w.iter()
                .map(|(o, z)| (*o, lift(z, d_den)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let signs = [1_i128, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
    let bracket=crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    for a in 0..32 {
        for b in 0..32 {
            let z = bracket[0][a][b];
            assert_eq!(z.re, r(0));
            assert_eq!(
                z.im,
                r(if a < 16 && b == 15 - a {
                    2 * signs[a] as i64
                } else {
                    0
                })
            );
            if space {
                let z = bracket[1][a][b];
                assert_eq!(z.re, r(0));
                assert_eq!(
                    z.im,
                    r(if a >= 16 && b == 47 - a {
                        2 * signs[a - 16] as i64
                    } else {
                        0
                    })
                );
            }
        }
    }
    fn above(m: u32, j: usize) -> i128 {
        if j == 31 || (m >> (j + 1)).count_ones() % 2 == 0 {
            1
        } else {
            -1
        }
    }
    fn ordered(
        x: &[u8],
        d: &[Vec<(usize, Gi)>],
        signs: &[i128; 16],
        d_den: i128,
        space: bool,
    ) -> Vec<(u32, Gi)> {
        let mut out = FxHashMap::default();
        out.insert(0u32, Gi(1, 0));
        for &a in x {
            let mut next = FxHashMap::default();
            for (m, y) in out {
                for &(j, z) in &d[a as usize] {
                    let c = y.mul(z);
                    if m & (1 << j) == 0 {
                        c.scale(above(m, j)).put(&mut next, m | (1 << j));
                    }
                    if j % 16 < 8 && (j < 16 || space) {
                        let k = (j & 16) + 15 - (j % 16);
                        if m & (1 << k) != 0 {
                            c.mul(Gi(0, 2 * signs[j % 16] * above(m, k)))
                                .put(&mut next, m ^ (1 << k));
                        }
                    }
                }
            }
            out = next;
        }
        out.into_iter()
            .map(|(m, z)| {
                let mut code = 0;
                for j in 0..32 {
                    if m & (1u32 << j) != 0 {
                        code = (code << 6) | (j + 1);
                    }
                }
                (code, z.scale(d_den.pow(4 - x.len() as u32)))
            })
            .collect()
    }
    let mut cache: FxHashMap<([u8; 4], u8), Vec<(u32, Gi)>> = FxHashMap::default();
    let pack = |n: i128| {
        let g = gcd(n, common);
        (
            i64::try_from(n / g).unwrap(),
            i64::try_from(common / g).unwrap(),
        )
    };
    let mut totals = Vec::new();
    for (i, raw) in raws.into_iter().enumerate() {
        let mut out_rows: FxHashMap<(usize, u32), Gi> = FxHashMap::default();
        for (k, z) in raw {
            let hit = &frame[k.v as usize * S + k.s as usize];
            if hit.is_empty() {
                continue;
            }
            let ops = cache.entry((k.word, k.len)).or_insert_with(|| {
                ordered(&k.word[..k.len as usize], &deriv, &signs, d_den, space)
            });
            let z = lift(&z, raw_den);
            for &(ord, w) in hit {
                let c = z.mul(w);
                for &(word, x) in ops.iter() {
                    c.mul(x).put(&mut out_rows, (ord, word));
                }
            }
        }
        let mut flat = out_rows.into_iter().collect::<Vec<_>>();
        flat.sort_unstable_by_key(|r| r.0);
        let mut w = std::io::BufWriter::new(
            std::fs::File::create(out.join(format!("probe-{i}.txt"))).unwrap(),
        );
        let mut max_depth = 0;
        for ((o, code), Gi(x, y)) in &flat {
            let word = &states[*o].pbw_word_simple_roots;
            max_depth = max_depth.max(word.len());
            write!(w, "{}", word.len()).unwrap();
            for r in word {
                write!(w, " {r}").unwrap();
            }
            let (a, b) = pack(*x);
            let (c, d) = pack(*y);
            writeln!(w, " {code} {a} {b} {c} {d}").unwrap();
        }
        w.flush().unwrap();
        eprintln!(
            "strict null Rarita probe {i}: {} collected ordered-word routes; depth {max_depth}",
            flat.len()
        );
        totals.push(
            serde_json::json!({"index":i,"routes":flat.len(),"max_depth":max_depth,
            "structural_zero":flat.is_empty()}),
        );
    }
    std::fs::write(out.join("compiled.json"),serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-literal-strict-Rarita-null-ordered-probes-v1",
        "strict_A3_plan_sha256":PLAN_SHA256,
        "ordered_word_format":"Each successive derivative is appended into a low six-bit slot as index plus one; rightmost acts first.",
        "raw_projection_rows_checked":matrix_cells,
        "raw_metric_vector_tests":["e10", if space {"e0"} else {"e0+e1"}],
        "chart_B5_p1":usize::from(space),
        "spinor_weight_coordinate_tests":[0,16],
        "probes":totals,
        "scope":"Strict H-only extraction, conditional only on the separately verified closed A3 on this actual candidate. Two vector times two spinor covectors generate the Rarita quotient under Spin(9)."
    })).unwrap()).unwrap();
}
