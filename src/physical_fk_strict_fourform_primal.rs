//! Exact highest ordinary G4 route in the same primal chart as the 77 A columns.
use super::*;
use crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis;
use crate::eleven_dimensional_bridge::vector_spinor_target_dual_basis_states;
use crate::eleven_dimensional_physical_curvature::physical_weyl_eq25_readout::ordinary_curvature_primal_charts;

type Op = (Vec<u8>, u32);

fn add<K: Ord + Clone>(m: &mut BTreeMap<K, ExactQi>, k: K, z: ExactQi) {
    if z.is_zero() {
        return;
    }
    let v = m.entry(k.clone()).or_insert_with(ExactQi::zero);
    v.add_assign(&z);
    if v.is_zero() {
        m.remove(&k);
    }
}

fn invert_join(a: &[Vec<ExactQi>]) -> Vec<Vec<ExactQi>> {
    let n = a.len();
    let mut x = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut v = row.clone();
            v.extend((0..n).map(|j| ExactQi::from_integer(i64::from(i == j))));
            v
        })
        .collect::<Vec<_>>();
    for i in 0..n {
        let l = (i..n).find(|&l| !x[l][i].is_zero()).unwrap();
        x.swap(i, l);
        let p = x[i][i].clone();
        let norm = p.real * p.real + p.imaginary * p.imaginary;
        let inv = ExactQi {
            real: p.real / norm,
            imaginary: -p.imaginary / norm,
        };
        x[i].iter_mut().for_each(|t| *t = t.multiply(&inv));
        let pivot = x[i].clone();
        for (j, row) in x.iter_mut().enumerate() {
            if j == i {
                continue;
            }
            let v = row[i].clone().scaled(&r(-1));
            for (t, p) in row.iter_mut().zip(&pivot) {
                t.add_assign(&p.multiply(&v));
            }
        }
    }
    for (i, row) in x.iter().enumerate() {
        for (j, z) in row[..n].iter().enumerate() {
            assert_eq!(*z, ExactQi::from_integer(i64::from(i == j)));
        }
    }
    x.into_iter().map(|row| row[n..].to_vec()).collect()
}

fn left_multiply(
    d: u8,
    source: BTreeMap<Op, ExactQi>,
    bracket: &[Vec<Vec<(u8, ExactQi)>>],
) -> BTreeMap<Op, ExactQi> {
    let mut out = BTreeMap::new();
    for ((p, m), z) in source {
        let bit = 1u32 << d;
        let signed = |slot: u8| {
            z.scaled(&r(if (m & ((1u32 << slot) - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            }))
        };
        if m & bit == 0 {
            add(&mut out, (p.clone(), m | bit), signed(d));
        }
        let mut b = m;
        while b != 0 {
            let j = b.trailing_zeros() as u8;
            b &= b - 1;
            for (axis, u) in &bracket[d as usize][j as usize] {
                let mut pp = p.clone();
                pp.push(*axis);
                pp.sort_unstable();
                add(&mut out, (pp, m ^ (1u32 << j)), signed(j).multiply(u));
            }
        }
    }
    out
}

#[test]
#[ignore = "symbolic matched strict ordinary four-form highest route"]
fn compile_literal_primal_highest_strict_fourform() {
    let plan_path = std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN").unwrap();
    let out = std::env::var_os("ADYNKRA_FK_PRIMAL_STRICT_G4_ROUTE").unwrap();
    let input = std::fs::read(plan_path).unwrap();
    let plan = StrictTypedA3Plan::from_bytes(&input).unwrap();
    let (s, v, p) = ordinary_curvature_primal_charts();
    let inverse = invert_join(&p.iter().map(|z| z.to_vec()).collect::<Vec<_>>());
    let nulls = [0_usize, 2, 4, 6].map(|a| inverse[a].clone());
    for i in 0..4 {
        for j in 0..4 {
            let mut gram = ExactQi::zero();
            for k in 0..V {
                gram.add_assign(
                    &nulls[i][k]
                        .multiply(&nulls[j][k])
                        .scaled(&r(lorentz_sign(k))),
                );
            }
            assert!(gram.is_zero());
        }
    }
    let sparse_transpose = |cols: &[Vec<(usize, ExactQi)>], rows: usize| {
        let mut m = vec![Vec::new(); rows];
        for (j, col) in cols.iter().enumerate() {
            for (i, z) in col {
                m[*i].push((j, z.clone()));
            }
        }
        m
    };
    let ds = sparse_transpose(&s, S);
    let form_names = (0..V)
        .flat_map(|a| (a + 1..V).flat_map(move |b| (b + 1..V).map(move |c| [a, b, c])))
        .collect::<Vec<_>>();
    let mut form_pull = vec![
        [
            ExactQi::zero(),
            ExactQi::zero(),
            ExactQi::zero(),
            ExactQi::zero()
        ];
        165
    ];
    for f in form_names {
        let i = form_layout(3).mask_to_index[f.iter().map(|j| 1usize << j).sum::<usize>()].unwrap();
        for k in 0..4 {
            let j = (0..4).filter(|&i| i != k).collect::<Vec<_>>();
            for (order, sign) in [
                ([0, 1, 2], 1),
                ([1, 2, 0], 1),
                ([2, 0, 1], 1),
                ([0, 2, 1], -1),
                ([2, 1, 0], -1),
                ([1, 0, 2], -1),
            ] {
                let mut z = ExactQi::from_integer(sign * if k % 2 == 0 { 1 } else { -1 });
                for e in 0..3 {
                    z = z.multiply(&nulls[j[e]][f[order[e]]]);
                }
                form_pull[i][k].add_assign(&z);
            }
        }
    }

    let states = vector_spinor_target_dual_basis_states();
    let mut frame = vec![Vec::new(); V * S];
    for (ord, h) in states.iter().enumerate() {
        for a in &h.raw_terms {
            let w = a.vector_weight_index as usize;
            let spin = a.spinor_weight_index as usize;
            for (v, c) in &v[w] {
                for (d, e) in &s[spin] {
                    let z = c.multiply(e).scaled(&rr(a.numerator, a.denominator));
                    frame[*v * S + *d].push((ord, z));
                }
            }
        }
    }
    let mut raw = BTreeMap::<(usize, [u8; 3], u8), ExactQi>::new();
    let mut central = BTreeMap::<(usize, u8, u8, u8), ExactQi>::new();
    let mut scale = BTreeMap::<(u8, u8, u8), ExactQi>::new();
    for t in &plan.terms {
        for k in 0..4 {
            let z = form_pull[t.output][k].scaled(&r(t.coefficient));
            if z.is_zero() {
                continue;
            }
            if t.kind == 2 {
                for sf in 0..S {
                    let (d, cd) = plan.gamma_c[t.k][sf];
                    add(
                        &mut scale,
                        (d as u8, sf as u8, 2 * k as u8),
                        z.times_i().scaled(&rr(11 * cd, 2)),
                    );
                }
                continue;
            }
            for sf in 0..S {
                let (f, cf) = plan.gamma_c[t.l][sf];
                for (target, w) in &frame[t.vector * S + sf] {
                    let z = z.multiply(w).scaled(&r(cf));
                    if t.kind == 1 {
                        add(
                            &mut central,
                            (*target, f as u8, t.axis as u8, 2 * k as u8),
                            z.times_i().scaled(&rr(1, 2)),
                        );
                    } else {
                        for e in 0..S {
                            let (d, cd) = plan.gamma_c[t.k][e];
                            add(
                                &mut raw,
                                (*target, [d as u8, e as u8, f as u8], 2 * k as u8),
                                z.scaled(&r(cd)),
                            );
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "strict ordinary G4 joined Cartesian routes: {}, {}, scale {}",
        raw.len(),
        central.len(),
        scale.len()
    );
    let tab = primal_covariant_translation_weight_basis();
    let bracket = (0..S)
        .map(|i| {
            (0..S)
                .map(|j| {
                    tab.iter()
                        .enumerate()
                        .filter_map(|(a, t)| {
                            let x = t[i][j];
                            let z = ExactQi {
                                real: x.re / 2,
                                imaginary: x.im / 2,
                            };
                            (!z.is_zero()).then_some((a as u8, z))
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let normal_word = |raw: &[u8]| {
        let mut out = BTreeMap::from([((vec![], 0u32), ExactQi::one())]);
        for &x in raw.iter().rev() {
            let mut y = BTreeMap::new();
            for (d, z) in &ds[x as usize] {
                for (m, c) in left_multiply(*d as u8, out.clone(), &bracket) {
                    add(&mut y, m, c.multiply(z));
                }
            }
            out = y;
        }
        out
    };
    let mut cache = BTreeMap::new();
    let mut result = BTreeMap::new();
    for ((ord, word, axis), z) in raw {
        for ((p, m), c) in cache.entry(word).or_insert_with(|| normal_word(&word)) {
            let mut all = p.clone();
            all.push(axis);
            all.sort_unstable();
            add(&mut result, (ord, all, *m), z.multiply(c));
        }
    }
    for ((ord, d, p0, axis), z) in central {
        for (i, u) in &ds[d as usize] {
            for (p1, c) in p[p0 as usize].iter().enumerate() {
                if c.is_zero() {
                    continue;
                }
                let mut all = vec![p1 as u8, axis];
                all.sort_unstable();
                add(
                    &mut result,
                    (ord, all, 1u32 << *i),
                    z.multiply(u).multiply(c),
                );
            }
        }
    }
    let mut scalar = BTreeMap::new();
    for ((d, s, axis), z) in scale {
        for ((p, m), c) in normal_word(&[d, s]) {
            let mut all = p;
            all.push(axis);
            all.sort_unstable();
            add(&mut scalar, (all, m), z.multiply(&c));
        }
    }
    let check_weight = |p: &Vec<u8>, m: u32, mut w: [i8; 5]| {
        for &j in p {
            if j != 10 {
                w[j as usize / 2] += if j % 2 == 0 { 2 } else { -2 };
            }
        }
        for b in (0..32).filter(|&b| m & (1u32 << b) != 0) {
            for (j, v) in w.iter_mut().enumerate() {
                *v += if b & (1 << (4 - j)) == 0 { 1 } else { -1 };
            }
        }
        w == [2, 2, 2, 2, 0]
    };
    let bad = result
        .keys()
        .filter(|(ord, p, m)| !check_weight(p, *m, states[*ord].doubled_weight))
        .count();
    let scalar_bad = scalar
        .keys()
        .filter(|(p, m)| !check_weight(p, *m, [0; 5]))
        .count();
    assert_eq!(
        (bad, scalar_bad),
        (0, 0),
        "strict ordinary G4 chart covariance"
    );
    assert!(!result.is_empty());
    let pack = |z: &ExactQi| {
        [
            *z.real.numer(),
            *z.real.denom(),
            *z.imaginary.numer(),
            *z.imaginary.denom(),
        ]
    };
    std::fs::write(out,serde_json::to_vec(&serde_json::json!({
        "schema":"11d-literal-ordinary-G4-highest-primal-route-v1",
        "doubled_weight":[2,2,2,2,0],
        "strict_A3_plan_sha256":PLAN_SHA256,
        "frame_routes":result.iter().map(|((o,p,m),z)|serde_json::json!([o,p,m,pack(z),states[*o].pbw_word_simple_roots])).collect::<Vec<_>>(),
        "independent_scale_routes":scalar.iter().map(|((p,m),z)|serde_json::json!([p,m,pack(z)])).collect::<Vec<_>>(),
        "scope":"Actual p-wedge-strict-A3 PBW row in the matched original H plus scale blocks, no hooks. This fixes an operator plan, not physical off-shell identification."
    })).unwrap()).unwrap();
}
