//! Highest exterior four-form restriction on the complete typed first Riemann kernel.
use super::*;
use std::collections::HashMap;

const FIXTURE: &str = "results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/";
const RIEMANN_HASH: &str = "0bdbdaac0fff833f660dbc316d762ee4e61683339c4946c258d31eefe58020c0";
const R: usize = 528;
const H: usize = H_DIM * S;
// Twice the literal potential, and an LCM of all rational Riemann basis denominators.
const CLEAR: i64 = 7920;

fn parse_rat(v: &serde_json::Value) -> (usize, i64, i64) {
    (
        v[0].as_u64().unwrap() as usize,
        v[1].as_str().unwrap().parse().unwrap(),
        v[2].as_str().unwrap().parse().unwrap(),
    )
}

fn wedge(word: &[usize]) -> Option<(u32, i64)> {
    let mut mask = 0u32;
    let mut sign = 1;
    for &d in word {
        let bit = 1u32 << d;
        if mask & bit != 0 {
            return None;
        }
        if (mask & !(bit - 1)).count_ones() % 2 != 0 {
            sign = -sign;
        }
        mask |= bit;
    }
    Some((mask, sign))
}

fn sample_masks() -> Vec<u32> {
    // Spread the tests across all spinor labels without targeting a single weight.
    let mut keys = Vec::new();
    for a in 0..S {
        for b in a + 1..S {
            for c in b + 1..S {
                for d in c + 1..S {
                    let mask = (1 << a) | (1 << b) | (1 << c) | (1 << d);
                    let mut key = u32::wrapping_mul(mask, 0x9e37_79b9);
                    key ^= key >> 16;
                    key = key.wrapping_mul(0x7feb_352d);
                    key ^= key >> 15;
                    keys.push((key, mask));
                }
            }
        }
    }
    keys.sort_unstable();
    keys.into_iter().take(48).map(|(_, m)| m).collect()
}

fn pow<const P: u64>(mut x: u64, mut n: u64) -> u64 {
    let mut z = 1;
    while n != 0 {
        if n & 1 != 0 {
            z = z * x % P;
        }
        x = x * x % P;
        n >>= 1;
    }
    z
}

fn minor<const P: u64>(rows: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>, u64) {
    let mut echelon: Vec<Option<Vec<u64>>> = vec![None; R];
    let mut row_ids = Vec::new();
    let mut col_ids = Vec::new();
    let mut determinant = 1u64;
    for (i, data) in rows.iter().enumerate() {
        let mut row = data
            .iter()
            .map(|&x| x.rem_euclid(P as i64) as u64)
            .collect::<Vec<_>>();
        for j in 0..R {
            let x = row[j];
            if x == 0 {
                continue;
            }
            if let Some(pivot) = &echelon[j] {
                for k in j + 1..R {
                    row[k] = (row[k] + P - x * pivot[k] % P) % P;
                }
                row[j] = 0;
            } else {
                // Keep the original pivot row and the newly detected column
                // for direct determinant verification after row selection.
                row_ids.push(i);
                col_ids.push(j);
                let inv = pow::<P>(x, P - 2);
                for k in j..R {
                    row[k] = row[k] * inv % P;
                }
                echelon[j] = Some(row);
                break;
            }
        }
        if row_ids.len() == R - 11 {
            break;
        }
    }
    // Independently evaluate the determinant in the published row and column
    // ordering, without relying on the earlier sparse pivot ordering.
    let mut a = row_ids
        .iter()
        .map(|&i| {
            col_ids
                .iter()
                .map(|&j| rows[i][j].rem_euclid(P as i64) as u64)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for k in 0..a.len() {
        let pivot = (k..a.len()).find(|&j| a[j][k] != 0).unwrap();
        if pivot != k {
            a.swap(k, pivot);
            determinant = P - determinant;
        }
        determinant = determinant * a[k][k] % P;
        let inv = pow::<P>(a[k][k], P - 2);
        let head = a[k].clone();
        for row in &mut a[k + 1..] {
            let x = row[k] * inv % P;
            if x != 0 {
                for j in k + 1..head.len() {
                    row[j] = (row[j] + P - x * head[j] % P) % P;
                }
            }
            row[k] = 0;
        }
    }
    (row_ids, col_ids, determinant)
}

#[test]
fn typed_first_riemann_kernel_restricted_by_literal_ordinary_fourform() {
    let Some(plan_path) = std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN") else {
        return;
    };
    let plan = StrictTypedA3Plan::from_bytes(&fs::read(plan_path).unwrap()).unwrap();
    let read = |filename| fs::read(std::path::Path::new(FIXTURE).join(filename)).unwrap();
    let fixture_raw = read("riemann-rational-kernel.json");
    assert_eq!(format!("{:x}", Sha256::digest(&fixture_raw)), RIEMANN_HASH);
    let fixture: serde_json::Value = serde_json::from_slice(&fixture_raw).unwrap();
    assert_eq!(
        fixture["column_layout"]["h_derivative"],
        serde_json::json!([0, H])
    );
    assert_eq!(
        fixture["column_layout"]["psi_wedge_imaginary_scaled"],
        serde_json::json!([H, H + 496])
    );
    let mut incidence = vec![Vec::<(usize, i64)>::new(); H + 496];
    for (j, vector) in fixture["free_unit_kernel_basis_num_den"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        for v in vector.as_array().unwrap() {
            let (col, n, d) = parse_rat(v);
            assert_eq!(CLEAR % d, 0);
            if col < incidence.len() {
                incidence[col].push((j, n * (CLEAR / d)));
            }
        }
    }

    // Translate the fundamental chart used by Input::basis into the certified
    // dual chart whose free spatial H coefficients are +1.
    let charge = real_charge();
    let mut frame = vec![Vec::<(usize, i64)>::new(); V * S];
    for h in 0..H_DIM {
        let v = h / S + 1;
        let s = h % S;
        let (dual, normalization) = (0..S)
            .filter_map(|j| {
                let x = i64::from(charge[j][s]);
                (x != 0).then_some((j, x))
            })
            .next()
            .unwrap();
        let typed = (v - 1) * S + dual;
        let input = Input::basis(h);
        assert!(
            input.dual_h[v]
                .iter()
                .any(|a| a.spin == dual && a.c == normalization)
        );
        assert_eq!(input.dual_h.iter().map(Vec::len).sum::<usize>(), 2);
        for (a, atoms) in input.dual_h.iter().enumerate() {
            for atom in atoms {
                frame[a * S + atom.spin].push((typed, atom.c * normalization));
            }
        }
    }
    let masks = sample_masks();
    let total_faces = lexicographic_combinations(3).len();
    let mut rows = vec![vec![0i64; R]; total_faces * masks.len()];
    let mut h_select = HashMap::<u32, Vec<(usize, usize, i64)>>::new();
    let mut psi_select = HashMap::<u32, Vec<(usize, usize, i64)>>::new();
    let mut pair = HashMap::new();
    for a in 0..S {
        for b in a + 1..S {
            pair.insert((1u32 << a) | (1u32 << b), H + pair.len());
        }
    }
    for (i, &mask) in masks.iter().enumerate() {
        for d in (0..S).filter(|&d| mask & (1 << d) != 0) {
            let triplet = mask ^ (1 << d);
            let sign = if (triplet >> d).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            h_select.entry(triplet).or_default().push((i, d, sign));
        }
        let labels = (0..S).filter(|&d| mask & (1 << d) != 0).collect::<Vec<_>>();
        for a in 0..4 {
            for b in a + 1..4 {
                let left = (1 << labels[a]) | (1 << labels[b]);
                let right = mask ^ left;
                let sign = if (a + b) % 2 == 1 { 1 } else { -1 };
                psi_select
                    .entry(left)
                    .or_default()
                    .push((i, pair[&right], sign));
            }
        }
    }

    let labels = (0..S)
        .filter(|&d| masks[0] & (1 << d) != 0)
        .collect::<Vec<_>>();
    let (frame_control_label, frame_control_sign) = (0..S)
        .filter_map(|d| {
            let z = i64::from(charge[d][0]);
            (z != 0).then_some((d, z))
        })
        .next()
        .unwrap();
    let controls = [
        frame_control_label * S + labels[0],
        pair[&((1u32 << labels[0]) | (1u32 << labels[1]))],
    ];
    let mut control_rows = [vec![0i64; rows.len()], vec![0i64; rows.len()]];
    let mut update = |face: usize, sample: usize, source: usize, factor: i64| {
        let i = sample * total_faces + face;
        if let Some(c) = controls.iter().position(|&x| source == x) {
            control_rows[c][i] += factor;
        }
        let row = &mut rows[i];
        for &(j, n) in &incidence[source] {
            row[j] = row[j].checked_add(n.checked_mul(factor).unwrap()).unwrap();
        }
    };
    for t in &plan.terms {
        match t.kind {
            0 => {
                for s in 0..S {
                    let (f, cf) = plan.gamma_c[t.l][s];
                    for e in 0..S {
                        let (d, cd) = plan.gamma_c[t.k][e];
                        let Some((triple, sg)) = wedge(&[d, e, f]) else {
                            continue;
                        };
                        let Some(dest) = h_select.get(&triple) else {
                            continue;
                        };
                        for &(h, x) in &frame[t.vector * S + s] {
                            for &(sample, deriv, w) in dest {
                                update(
                                    t.output,
                                    sample,
                                    h * S + deriv,
                                    2 * t.coefficient * cf * cd * sg * w * x,
                                );
                            }
                        }
                    }
                }
            }
            // This scale register is iD_aD_b. The scalar potential has an
            // extra 11i/2, so the doubled top coefficient is -11.
            2 => {
                for s in 0..S {
                    let (d, c) = plan.gamma_c[t.k][s];
                    let Some((left, sg)) = wedge(&[d, s]) else {
                        continue;
                    };
                    let Some(dest) = psi_select.get(&left) else {
                        continue;
                    };
                    for &(sample, source, w) in dest {
                        update(t.output, sample, source, -11 * t.coefficient * c * sg * w);
                    }
                }
            }
            1 => {} // contains explicit momentum; cannot enter the top exterior grade.
            _ => unreachable!(),
        }
    }

    // Coefficientwise check against the full ordered PBW potential emitter,
    // once with a nonzero H register and once with an imaginary scale register.
    let mut control_checks = Vec::new();
    for (j, expected) in control_rows.iter().enumerate() {
        let mut faces = Vec::new();
        for (i, &value) in expected.iter().enumerate() {
            if value != 0 && !faces.contains(&(i % total_faces)) {
                faces.push(i % total_faces);
                if faces.len() == 4 {
                    break;
                }
            }
        }
        assert_eq!(
            faces.len(),
            4,
            "no positive control in register {}",
            controls[j]
        );
        let mut input = Input::basis(if j == 0 { 0 } else { H_DIM });
        if j == 0 {
            for x in input.dual_h.iter_mut().flatten() {
                x.word = append(0, labels[0]);
                x.c *= frame_control_sign;
            }
        } else {
            input.scale[0].word = append(append(0, labels[0]), labels[1]);
        }
        let actual = plan.threeform(&input, Some(&faces)).unwrap();
        let mut nonzero = 0;
        for (i, &mask) in masks.iter().enumerate() {
            for &face in &faces {
                let index = (
                    face,
                    OrderedSuperderivativeMonomial {
                        exterior_spinor_mask: mask,
                        momentum: FormalMomentumMonomial::constant(),
                    },
                );
                let z = actual.get(&index).cloned().unwrap_or_else(ExactQi::zero);
                let real = if j == 0 {
                    assert_eq!(z.imaginary, r(0));
                    z.real
                } else {
                    assert_eq!(z.real, r(0));
                    -z.imaginary
                };
                let a = expected[i * total_faces + face];
                assert_eq!(
                    real * r(2),
                    r(a),
                    "PBW control {j} face {face} mask {mask:#x}"
                );
                nonzero += usize::from(a != 0);
            }
        }
        assert!(nonzero > 0);
        control_checks.push(serde_json::json!({
            "register":controls[j], "faces":faces,
            "compared_coefficients":faces.len()*masks.len(),
            "nonzero_coefficients":nonzero
        }));
    }

    // Independently known ordinary vector gauges give an exact upper bound
    // on the sampled rank. Check all rows with integer arithmetic, not mod p.
    let hook_raw = read("hook-sample-rational-kernel.json");
    let hook: serde_json::Value = serde_json::from_slice(&hook_raw).unwrap();
    assert_eq!(hook["riemann_basis_sha256"], RIEMANN_HASH);
    let gauges = hook["kernel_coefficients_in_riemann_basis"]
        .as_array()
        .unwrap();
    assert_eq!(gauges.len(), 11);
    let gauges = gauges
        .iter()
        .map(|v| {
            v.as_array()
                .unwrap()
                .iter()
                .map(|e| {
                    let (j, n, d) = parse_rat(e);
                    assert_eq!(11 % d, 0);
                    (j, n * (11 / d))
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert!(rows.iter().any(|r| r.iter().any(|&x| x != 0)));
    for (i, row) in rows.iter().enumerate() {
        for (g, gauge) in gauges.iter().enumerate() {
            let z: i128 = gauge
                .iter()
                .map(|&(j, n)| i128::from(n) * i128::from(row[j]))
                .sum();
            assert_eq!(z, 0, "vector gauge {g} on projected exterior/face row {i}");
        }
    }

    let all_faces = lexicographic_combinations(3);
    let cert = |p: u64, (r, c, d): (Vec<usize>, Vec<usize>, u64)| {
        let witness = r
            .iter()
            .map(|&i| {
                let face = all_faces[i % total_faces]
                    .iter()
                    .fold(0u32, |m, &x| m | 1 << x);
                serde_json::json!([masks[i / total_faces], face])
            })
            .collect::<Vec<_>>();
        assert_ne!(d, 0);
        serde_json::json!({"prime":p,"rank":r.len(),"rows_D4_mask_A3_face_mask":witness,
                          "column_ordinals_in_riemann_basis":c,"scaled_determinant":d})
    };
    let a = cert(1073741783, minor::<1073741783>(&rows));
    let b = cert(1073741723, minor::<1073741723>(&rows));
    eprintln!(
        "ordinary A3 top on typed Riemann kernel: rows={} rank={} / {} at two primes (second rank {})",
        rows.len(),
        a["rank"],
        R,
        b["rank"]
    );
    assert_eq!(a["rank"], R - 11);
    assert_eq!(a["rank"], b["rank"]);
    if let Some(p) = std::env::var_os("ADYNKRA_FK_FIRST_ORDINARY_GAUGE_RECEIPT") {
        let payload = serde_json::json!({
            "schema":"11d-hook-free-typed-riemann-ordinary-g4-leading-kernel-v1",
            "scope":"Only the first homogeneous gauge grade, p-independent D4 component of the literal A3",
            "typed_riemann_basis_sha256":RIEMANN_HASH,
            "known_vector_gauges_sha256":format!("{:x}", Sha256::digest(&hook_raw)),
            "literal_A3_plan_sha256":PLAN_SHA256,"riemann_basis_dimension":R,
            "physical_interpretation":"Injectivity of wedging a momentum-independent three-form by the formal momentum gives the same rank lower bound on leading G4",
            "a3_rational_scaling":2*CLEAR,"selected_D4_masks":masks,
            "tested_rows":rows.len(),"known_vector_gauge_checks":rows.len()*gauges.len(),
            "direct_ordered_PBW_controls":control_checks,
            "minors":[a,b]
        });
        fs::write(p, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
    }
}
