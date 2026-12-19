//! Independent ordered-PBW controls for a GPU potential test and the exact
//! residual of the closure-preserving extraction built from that potential.
use super::*;
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, FormalMomentumMonomial, OrderedSuperderivativeMonomial,
    left_multiply_d,
};

fn get_u32(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

fn gamma_word(mask: usize, s: usize) -> (usize, i64) {
    let charge = real_charge();
    let mut p = (0..S).find(|&a| charge[a][s] != 0).unwrap();
    let mut z = i64::from(charge[p][s]);
    for a in (0..V).rev().filter(|&a| mask & (1 << a) != 0) {
        let (q, g) = gamma_columns()[a][p];
        p = q;
        z *= g * lorentz_sign(a);
    }
    (p, z)
}

fn exact_probe_cell(
    data: &[u8],
    counts: [usize; 3],
    table_offset: usize,
    terms_offset: usize,
    which: usize,
    form: usize,
    lane: usize,
    pair: u32,
) -> ExactQi {
    let mut cursor = terms_offset;
    let mut result = ExactQi::zero();
    let mut target = OrderedSuperderivativeMonomial {
        exterior_spinor_mask: pair,
        momentum: FormalMomentumMonomial::constant(),
    };
    target.momentum.exponents[0] = 1;
    let mut apply = |ds: &[usize], coeff: i64, has_q: bool| {
        if ds.iter().fold(0, |m, &a| m | (1_u32 << a)) & pair != pair {
            return;
        }
        let initial = if has_q {
            CanonicalSuperPolynomial::scalar(ExactQi::i().scaled(&rr(coeff, 2)))
                .multiply_momentum(0)
                .unwrap()
        } else {
            CanonicalSuperPolynomial::scalar(ExactQi::from_integer(coeff))
        };
        let word = ds
            .iter()
            .rev()
            .try_fold(initial, |p, &d| left_multiply_d(d, &p))
            .unwrap();
        if let Some(value) = word.terms.get(&target) {
            result.add_assign(value);
        }
    };
    for (kind, n) in counts.into_iter().enumerate() {
        for _ in 0..n {
            let [c, j, k, l, v, p, z] =
                std::array::from_fn::<_, 7, _>(|x| get_u32(data, cursor + 4 * x) as i32);
            cursor += 28;
            if c as usize != which
                || j as usize != form
                || (kind == 1 && p != 0)
                || (kind == 2 && lane != 0)
            {
                continue;
            }
            for spin in 0..S {
                if kind == 2 {
                    let (a, g) = gamma_word(k as usize, spin);
                    apply(&[a, spin], -11 * i64::from(z) * g, true);
                    continue;
                }
                let slot = table_offset + 2 * ((lane * V + v as usize) * S + spin);
                let h = data[slot] as usize;
                let h_sign = i64::from(data[slot + 1] as i8);
                let (f, fs) = gamma_word(l as usize, spin);
                let coefficient = i64::from(z) * h_sign * fs;
                if kind == 1 {
                    apply(&[f, h], coefficient, true);
                } else {
                    for e in 0..S {
                        let (a, g) = gamma_word(k as usize, e);
                        apply(&[a, e, f, h], coefficient * g, false);
                    }
                }
            }
        }
    }
    result
}

#[test]
fn potential_level_gravitino_gauge_variation_on_certified_lifts() {
    let Some(work) = std::env::var_os("ADYNKRA_FK_CLOSED_DESCENDANT_GAUGE_WORK") else {
        return;
    };
    let work = PathBuf::from(work);
    let input = fs::read(work.join("potentials.bin")).unwrap();
    let output = fs::read(work.join("normal.bin")).unwrap();
    let spec: serde_json::Value =
        serde_json::from_slice(&fs::read(work.join("potential-spec.json")).unwrap()).unwrap();
    assert_eq!(
        spec["payload_sha256"],
        format!("{:x}", Sha256::digest(&input))
    );
    assert_eq!(&input[..8], b"FKPOT516");
    assert_eq!(&output[..8], b"FKPRES16");
    let forms = lexicographic_combinations(3);
    let header: [usize; 5] = std::array::from_fn(|j| get_u32(&input, 8 + 4 * j) as usize);
    assert_eq!(header[0], forms.len());
    assert_eq!(spec["three_form_indices"], serde_json::json!(forms));
    let count = header[1];
    let table_offset = 28 + 12 * S;
    let masks_offset = table_offset + 2 * V * V * S;
    let masks = (0..count)
        .map(|j| get_u32(&input, masks_offset + 4 * j))
        .collect::<Vec<_>>();
    assert_eq!(spec["ordered_pair_masks"], serde_json::json!(masks));
    assert_eq!(get_u32(&output, 8) as usize, forms.len());
    assert_eq!(get_u32(&output, 12) as usize, count);
    assert_eq!(output.len(), 16 + 8 * 2 * forms.len() * V * count);
    let get = |which: usize, form: usize, lane: usize, pair: usize| -> i64 {
        let at = 16 + 8 * (((which * forms.len() + form) * V + lane) * count + pair);
        i64::from_le_bytes(output[at..at + 8].try_into().unwrap())
    };
    let counts = [header[2], header[3], header[4]];
    let mut controls = Vec::new();
    for which in 0..2 {
        let mut nonzero = Vec::new();
        for (j, label) in forms.iter().enumerate() {
            for lane in 0..V {
                for pair in 0..count {
                    let value = get(which, j, lane, pair);
                    if value != 0 {
                        // The original G4 and the added exact potential
                        // both obey p wedge A K=0. At q0 each nonzero
                        // potential cell therefore includes form axis 0.
                        assert!(
                            label.contains(&0),
                            "potentials violate their known curvature descent"
                        );
                        nonzero.push((value.abs(), j, lane, pair, value));
                    }
                }
            }
        }
        assert!(!nonzero.is_empty());
        nonzero.sort_unstable_by(|a, b| b.cmp(a));
        let zero = (forms.len() - 1, which, which);
        let mut probes = nonzero
            .into_iter()
            .take(6)
            .map(|(_, j, l, d, v)| (j, l, d, v))
            .collect::<Vec<_>>();
        probes.push((zero.0, zero.1, zero.2, 0));
        for (j, lane, pair, value) in probes {
            let x = exact_probe_cell(
                &input,
                counts,
                table_offset,
                masks_offset + 4 * count,
                which,
                j,
                lane,
                masks[pair],
            );
            assert_eq!(
                x,
                ExactQi::i().scaled(&rr(value, 2)),
                "CUDA differs from literal ordered D multiplication"
            );
            controls.push((which, j, lane, masks[pair], value));
        }
    }
    let triples =
        serde_json::from_value::<Vec<[usize; 3]>>(spec["triple_controls"].clone()).unwrap();
    let mut rows = BTreeMap::<([usize; 3], usize, usize), [Ratio<i64>; 2]>::new();
    for trip in triples {
        for lane in 0..V {
            for which in 0..2 {
                let mut dp = SpinForm::new();
                for (j, &outer) in trip.iter().enumerate() {
                    let mask = trip
                        .iter()
                        .filter(|&&z| z != outer)
                        .fold(0, |m, &d| m | (1 << d));
                    let index = masks.iter().position(|&z| z == mask).unwrap();
                    for k in 0..forms.len() {
                        let value = get(which, k, lane, index);
                        if value != 0 {
                            dp.insert(
                                k * S + outer,
                                ExactQi::from_integer(if j == 1 { -value } else { value }),
                            );
                        }
                    }
                }
                let curl =
                    momentum_wedge(&split_three_form_potential(&dp).gravitino_potential, 1, 0);
                for (r, x) in curl {
                    assert_eq!(*x.imaginary.numer(), 0);
                    rows.entry((trip, lane, r)).or_insert([rational_zero(); 2])[which] = x.real;
                }
            }
        }
    }
    let nonzero = [
        rows.values().filter(|x| *x[0].numer() != 0).count(),
        rows.values().filter(|x| *x[1].numer() != 0).count(),
    ];
    let first = rows.first_key_value().unwrap();
    let second = rows.iter().find(|(_, v)| *det2(first.1, v).numer() != 0);
    let (rank, minor) = if let Some(second) = second {
        let det = det2(first.1, second.1);
        (
            2,
            Some(serde_json::json!({"rows":[label(first),label(second)],
            "determinant":[*det.numer(),*det.denom()]})),
        )
    } else {
        (1, None)
    };
    eprintln!(
        "closed split curl on gauge: nonzero {:?}, rank {rank} on p0^2 D3",
        nonzero
    );
    assert!(nonzero[0] > 0);
    let receipt = serde_json::json!({
        "schema":"11d-potential-level-gravitino-exact-potential-ambiguity-gauge-screen-v1",
        "potential_input_sha256":format!("{:x}",Sha256::digest(&input)),
        "device_coefficients_sha256":format!("{:x}",Sha256::digest(&output)),
        "independent_literal_controls":controls,
        "tested_momentum_axis":0,
        "tested_PBW_triples":spec["triple_controls"],
        "candidate_and_exact_shift_nonzeros":nonzero,"joint_sample_rank":rank,
        "minor":minor,
        "scope":"This specific auxiliary/gravitino split and its one exact-potential ambiguity; not a classification of all higher-order gravitino extractions.",
    });
    if let Some(out) = std::env::var_os("ADYNKRA_FK_CLOSED_DESCENDANT_GAUGE_RECEIPT") {
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

fn rational_zero() -> Ratio<i64> {
    r(0)
}
fn det2(a: &[Ratio<i64>; 2], b: &[Ratio<i64>; 2]) -> Ratio<i64> {
    a[0] * b[1] - a[1] * b[0]
}
fn label((j, v): (&([usize; 3], usize, usize), &[Ratio<i64>; 2])) -> serde_json::Value {
    serde_json::json!({"descending_D_triple":j.0,"gauge_lane":j.1,"curl_row":j.2,
        "column_num_den":v.map(|w|[*w.numer(),*w.denom()])})
}
