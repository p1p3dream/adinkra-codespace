//! Uncompressed scalar-factorization oracle for the actual X5 operator row.
//! The scalar multiplies on the right in the charge-normalized source chart.

use std::collections::BTreeMap;

use num_complex::Complex;
use num_rational::Ratio;

use super::{
    GPU_FX_PRIMES, GaussianResidue as Z, RecoupledSourceTerm, gaussian_inverse, i128_mod,
    inverse_mod, multiply_mod, right_wedge_sign,
};
use crate::eleven_dimensional_b5_majorana_target_join::{
    exact_target_join, primal_covariant_translation_weight_basis,
};
use crate::eleven_dimensional_majorana::real_charge_conjugation;

type Q = Complex<Ratio<i64>>;
type Exact = Vec<Vec<Q>>;
type Polynomial = BTreeMap<([u8; 3], u32), Z>;
type Rows = [Polynomial; 32];
type Bracket = [[[(usize, Z); 11]; 32]; 32];

fn q(x: i64) -> Q {
    Q::new(Ratio::from_integer(x), Ratio::from_integer(0))
}

fn reduce(x: Q, p: u32) -> Z {
    let reduce_one = |r: Ratio<i64>| {
        let den = i128_mod(i128::from(*r.denom()), p);
        assert_ne!(den, 0);
        multiply_mod(i128_mod(i128::from(*r.numer()), p), inverse_mod(den, p), p)
    };
    Z {
        real: reduce_one(x.re),
        imaginary: reduce_one(x.im),
    }
}

fn source_charge_inverse() -> Exact {
    let map = exact_target_join();
    let u = &map.majorana_to_spinor;
    let j = &map.spinor_to_majorana;
    let c = real_charge_conjugation();
    let mut p = vec![vec![q(0); 32]; 32];
    let mut inverse = p.clone();
    for a in 0..32 {
        for b in 0..32 {
            for i in 0..32 {
                for k in 0..32 {
                    if c[i][k] != 0 {
                        // Phi_b = sum_a P[a,b] Psi_a, where P=U C^-1 U^t.
                        // The row operator therefore transforms by (P^t)^-1.
                        p[b][a] -= u[a][i] * u[b][k] * q(c[i][k].into());
                        inverse[a][b] += j[i][b] * j[k][a] * q(c[i][k].into());
                    }
                }
            }
        }
    }
    for a in 0..32 {
        for b in 0..32 {
            let x: Q = (0..32).map(|k| p[a][k] * inverse[k][b]).sum();
            assert_eq!(x, q(i64::from(a == b)));
        }
    }
    inverse
}

fn bracket_at(p: u32, tab: &[Exact]) -> Bracket {
    std::array::from_fn(|a| {
        std::array::from_fn(|b| std::array::from_fn(|i| (i, reduce(tab[i][a][b] / q(2), p))))
    })
}

fn rank_at_nonnull(tab: &Bracket, p: u32) -> usize {
    let mut a = std::array::from_fn::<_, 32, _>(|i| {
        std::array::from_fn::<_, 32, _>(|j| tab[i][j][0].1.add(tab[i][j][1].1, p))
    });
    let mut rank = 0;
    for j in 0..32 {
        let Some(k) = (rank..32).find(|&i| !a[i][j].is_zero()) else {
            continue;
        };
        a.swap(rank, k);
        let x = gaussian_inverse(a[rank][j], p);
        for i in rank + 1..32 {
            let k = a[i][j].multiply(x, p).negate(p);
            if k.is_zero() {
                continue;
            }
            for c in j..32 {
                a[i][c] = a[i][c].add(k.multiply(a[rank][c], p), p);
            }
        }
        rank += 1;
    }
    rank
}

fn accumulate(row: &mut Polynomial, key: ([u8; 3], u32), z: Z, p: u32) {
    let value = row.get(&key).copied().unwrap_or_default().add(z, p);
    if value.is_zero() {
        row.remove(&key);
    } else {
        row.insert(key, value);
    }
}

fn signed(z: Z, positive: bool, p: u32) -> Z {
    if positive { z } else { z.negate(p) }
}

fn left_i(mask: u32, bit: usize) -> Option<(u32, bool)> {
    let x = 1u32 << bit;
    (mask & x != 0).then(|| (mask ^ x, (mask & (x - 1)).count_ones() % 2 == 0))
}

fn shifted(pa: [u8; 3], axis: usize) -> [u8; 3] {
    assert_eq!(pa[2], u8::MAX);
    let mut pa = [pa[0], pa[1], axis as u8];
    pa.sort_unstable();
    pa
}

fn readout(
    terms: &[RecoupledSourceTerm],
    bracket: &Bracket,
    charge: &Exact,
    p: u32,
) -> (Rows, Rows) {
    let mut lead: Rows = Default::default();
    let mut cubic: Rows = Default::default();
    // Actual certified highest X5 derivative f=0, coefficient one.
    readout_route(terms.iter().copied(), bracket, charge, p, 0, q(1), &mut lead, &mut cubic);
    (lead, cubic)
}

fn readout_route(
    terms: impl IntoIterator<Item=RecoupledSourceTerm>,
    bracket: &Bracket,
    charge: &Exact,
    p: u32,
    f: usize,
    scale: Q,
    lead: &mut Rows,
    cubic: &mut Rows,
) {
    let chart = charge
        .iter()
        .map(|row| {
            row.iter()
                .enumerate()
                .filter(|(_, x)| **x != q(0))
                .map(|(b, &x)| (b, reduce(x * scale, p)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let edges = bracket[f].iter().enumerate().flat_map(|(bit, axes)|
        axes.iter().filter(|(_, g)| !g.is_zero()).map(move |&(ax,g)| (bit,ax,g))
    ).collect::<Vec<_>>();
    for t in terms {
        let m = t.exterior_mask;
        assert_eq!(m.count_ones(), 12);
        let pair = [t.momentum_pair[0], t.momentum_pair[1], u8::MAX];
        for &(b, phase) in &chart[t.free_spinor as usize] {
            let coeff = phase.scale(i128_mod(t.coefficient, p), p);
            if let Some(s) = right_wedge_sign(m, f) {
                accumulate(&mut lead[b], (pair, m | (1 << f)), signed(coeff, s > 0, p), p);
            }
            for &(bit, ax, g) in &edges {
                if let Some((out, sign)) = left_i(m, bit) {
                    accumulate(
                        &mut cubic[b],
                        (shifted(pair, ax), out),
                        signed(coeff.multiply(g, p), sign, p),
                        p,
                    );
                }
            }
        }
    }
}

fn trace_i(rows: &Rows, p: u32) -> Polynomial {
    let mut out = Polynomial::new();
    for (b, r) in rows.iter().enumerate() {
        for (&(pa, m), &x) in r {
            if let Some((mask, sign)) = left_i(m, b) {
                accumulate(&mut out, (pa, mask), signed(x, sign, p), p);
            }
        }
    }
    out
}

fn expand_multiplier(poly: &Polynomial, b: &Bracket, p: u32) -> (Rows, Rows) {
    let mut l: Rows = Default::default();
    let mut c: Rows = Default::default();
    for (&(pa, m), &x) in poly {
        assert_eq!(m.count_ones(), 12);
        for j in 0..32 {
            if let Some(s) = right_wedge_sign(m, j) {
                accumulate(&mut l[j], (pa, m | (1 << j)), signed(x, s > 0, p), p);
            }
            let mut occupied = m;
            while occupied != 0 {
                let a = occupied.trailing_zeros() as usize;
                occupied &= occupied - 1;
                let (mask, sign) = left_i(m, a).unwrap();
                for &(ax, z) in &b[a][j] {
                    if !z.is_zero() {
                        // Right contraction on even degree is minus left contraction.
                        accumulate(
                            &mut c[j],
                            (shifted(pa, ax), mask),
                            signed(x.multiply(z, p), !sign, p),
                            p,
                        );
                    }
                }
            }
        }
    }
    (l, c)
}

fn residual(mut expected: Rows, observed: &Rows, p: u32) -> usize {
    for i in 0..32 {
        for (&k, &x) in &observed[i] {
            accumulate(&mut expected[i], k, x.negate(p), p);
        }
    }
    expected.iter().map(Polynomial::len).sum()
}

fn solve(l: &Rows, c: &Rows, b: &Bracket, p: u32) -> (usize, usize, usize, usize) {
    let mut m = trace_i(l, p);
    for z in m.values_mut() {
        *z = z.scale(inverse_mod(20, p), p);
    }
    let (l0, c0) = expand_multiplier(&m, b, p);
    (
        m.len(),
        residual(l0, l, p),
        residual(c0, c, p),
        trace_i(c, p).len(),
    )
}

#[cfg(test)]
pub(super) fn x2_uncompressed_division(
    routes: &[(usize, usize, i64, BTreeMap<u64, i128>)],
) -> serde_json::Value {
    use num_bigint::BigInt;
    let chart = source_charge_inverse();
    let tr = primal_covariant_translation_weight_basis();
    let gcd = |mut a: i64, mut b: i64| {
        while b != 0 { (a, b) = (b, a % b); }
        a
    };
    let dc = chart.iter().flatten()
        .flat_map(|z| [*z.re.denom(), *z.im.denom()])
        .fold(1, |a,b| a/gcd(a,b)*b);
    let db = tr.iter().flatten().flatten()
        .flat_map(|z| [*(z.re/2).denom(), *(z.im/2).denom()])
        .fold(1, |a,b| a/gcd(a,b)*b);
    let numerator_l1 = |z: Q, den: i64| {
        let x = z*q(den);
        assert_eq!((*x.re.denom(),*x.im.denom()), (1,1));
        x.re.numer().abs()+x.im.numer().abs()
    };
    let charge_l1 = chart.iter()
        .map(|r| r.iter().map(|&z| numerator_l1(z,dc)).sum::<i64>())
        .max().unwrap();
    let bracket_l1 = tr.iter().flatten().flatten()
        .map(|&z| numerator_l1(z/q(2),db)).sum::<i64>();
    let transport_l1 = routes.iter().map(|(_, _, w, jet)|
        jet.values().map(|&v| BigInt::from(v.unsigned_abs())*w.abs()).sum::<BigInt>()
    ).sum::<BigInt>();
    // After clearing 8*dc*20*db, the leading residual is bounded
    // by 21*db*L. The cubic residual is bounded by 21*bracket_l1*L.
    // L already includes all transported routes and the exact charge join.
    let modulus = GPU_FX_PRIMES.into_iter().map(BigInt::from).product::<BigInt>();
    let den = 8*dc*20*db;
    let bound = &transport_l1 * charge_l1 * (21*db).max(21*bracket_l1);
    assert!(bound < modulus && GPU_FX_PRIMES.iter().all(|&p| den % i64::from(p) != 0));
    let fields = GPU_FX_PRIMES.map(|p| {
        let b = bracket_at(p, &tr);
        assert_eq!(rank_at_nonnull(&b,p),32);
        let mut l: Rows = Default::default();
        let mut c: Rows = Default::default();
        for &(_, f, w, ref jet) in routes {
            let terms = jet.iter().map(|(&k,&coefficient)| {
                let m = (k >> 32) as u8;
                RecoupledSourceTerm { momentum_pair:[m&15,m>>4], exterior_mask:k as u32,
                    free_spinor:((k>>40)&31) as u8, coefficient }
            });
            let z=Q::new(Ratio::from_integer(0),Ratio::new(w,8));
            readout_route(terms,&b,&chart,p,f,z,&mut l,&mut c);
        }
        let mut m = trace_i(&l, p);
        for v in m.values_mut() { *v = v.scale(inverse_mod(20,p),p); }
        let (mut rl, mut rc) = expand_multiplier(&m,&b,p);
        let summarize = |expected: &mut Rows, actual: &Rows| {
            for (r, q) in expected.iter_mut().zip(actual) {
                for (&k,&v) in q { accumulate(r,k,v.negate(p),p); }
            }
            let witness = expected.iter().enumerate().find_map(|(j,r)|
                r.first_key_value().map(|(&(momentum,mask),z)|
                    serde_json::json!({"row":j,"momentum":momentum,"mask":mask,
                        "real":z.real,"imaginary":z.imaginary})));
            serde_json::json!({"residual_rows":expected.iter().map(Polynomial::len).sum::<usize>(),
                "first_nonzero_residual":witness})
        };
        let leading=summarize(&mut rl,&l);
        let cubic=summarize(&mut rc,&c);
        eprintln!("X2 exact row prime {p}: leading {}, cubic {}",leading["residual_rows"],cubic["residual_rows"]);
        serde_json::json!({"prime":p,"multiplier_support":m.len(),
            "ungauged_leading_rows":l.iter().map(Polynomial::len).sum::<usize>(),
            "ungauged_cubic_rows":c.iter().map(Polynomial::len).sum::<usize>(),
            "leading":leading,"cubic":cubic})
    });
    let factors = fields.iter().all(|v|
        v["leading"]["residual_rows"] == 0 && v["cubic"]["residual_rows"] == 0);
    serde_json::json!({"schema":"11d-corrected-scalar-candidate-actual-X2-uncompressed-v1",
        "characteristic_zero_factorization":factors,"signed_numerator_bound":bound.to_string(),
        "prime_product":modulus.to_string(),"common_denominator":den,
        "transport_L1":transport_l1.to_string(),"charge_scaled_L1_bound":charge_l1,
        "bracket_scaled_L1_bound":bracket_l1,"fields":fields})
}

/// A failure of the highest exterior equation already excludes scalar
/// factorization of the frame row. A pass tests only that first equation.
pub(super) fn frame_highest_exterior_scalar_test(jet: &BTreeMap<u64,i128>) -> serde_json::Value {
    use crate::eleven_dimensional_level16_couplings::right_contraction_sign;
    let chart=source_charge_inverse();
    let fields=GPU_FX_PRIMES.map(|p| {
        let chart=chart.iter().map(|r| r.iter().enumerate().filter(|(_,z)|**z!=q(0))
            .map(|(j,&z)|(j,reduce(z,p))).collect::<Vec<_>>()).collect::<Vec<_>>();
        let mut candidate=Polynomial::new();
        let mut observed: Rows=Default::default();
        let inv=inverse_mod(21,p);
        for (&k,&v) in jet {
            let m=k as u32;
            let xy=(k>>32) as u8;
            let free=((k>>40)&31) as usize;
            let pa=[xy&15,xy>>4,u8::MAX];
            for &(j,c) in &chart[free] {
                let x=c.scale(i128_mod(v,p),p);
                accumulate(&mut observed[j],(pa,m),x.negate(p),p);
                if let Some(s)=right_contraction_sign(m,j) {
                    accumulate(&mut candidate,(pa,m^(1<<j)),signed(x.scale(inv,p),s>0,p),p);
                }
            }
        }
        for (&(pa,m),&v) in &candidate {
            assert_eq!(m.count_ones(),11);
            for (j,r) in observed.iter_mut().enumerate() {
                if let Some(s)=right_wedge_sign(m,j) {
                    accumulate(r,(pa,m|(1<<j)),signed(v,s>0,p),p);
                }
            }
        }
        let witness=observed.iter().enumerate().find_map(|(row,r)|r.first_key_value()
            .map(|(&(pa,mask),z)|serde_json::json!({"row":row,"momentum":pa,"mask":mask,"real":z.real,"imaginary":z.imaginary})));
        serde_json::json!({"prime":p,"multiplier_support":candidate.len(),
            "residual_rows":observed.iter().map(Polynomial::len).sum::<usize>(),"first_residual":witness})
    });
    serde_json::json!({"scope":"Highest exterior equation of the matched frame row before either hook. A nonzero row disproves factoring the frame itself through the scalar; a zero test does not check lower bands.",
        "fields":fields})
}

#[test]
#[ignore = "export exact normalized tables for the CUDA sparse replay"]
fn corrected_candidate_cuda_replay_tables() {
    use std::io::{BufWriter, Write};
    let file = std::env::var_os("ADYNKRA_FK_EXACT_X5_CUDA_TABLES").unwrap();
    let out = std::fs::OpenOptions::new().create_new(true).write(true).open(file).unwrap();
    let mut w = BufWriter::new(out);
    let chart = source_charge_inverse();
    let bracket = primal_covariant_translation_weight_basis();
    w.write_all(b"X5EXACT1").unwrap();
    for p in GPU_FX_PRIMES {
        w.write_all(&p.to_le_bytes()).unwrap();
        let mut z = |x: Z| {
            w.write_all(&x.real.to_le_bytes()).unwrap();
            w.write_all(&x.imaginary.to_le_bytes()).unwrap();
        };
        for row in &chart {
            for &x in row { z(reduce(x,p)); }
        }
        for row in bracket_at(p,&bracket) {
            for pair in row {
                for (_,x) in pair { z(x); }
            }
        }
    }
    w.flush().unwrap();
}

#[test]
fn scalar_weyl_division_keeps_only_the_two_bands_and_detects_mutations() {
    let tab = primal_covariant_translation_weight_basis();
    for p in GPU_FX_PRIMES {
        let b = bracket_at(p, &tab);
        assert_eq!(rank_at_nonnull(&b, p), 32);
        let m = Polynomial::from([
            (
                ([0, 0, 255], 0xfff),
                Z {
                    real: 3,
                    imaginary: p - 1,
                },
            ),
            (
                ([1, 6, 255], 0x00fff000),
                Z {
                    real: 11,
                    imaginary: 31,
                },
            ),
        ]);
        let (mut l, mut c) = expand_multiplier(&m, &b, p);
        assert_eq!(solve(&l, &c, &b, p), (2, 0, 0, 0));
        // A cubic mutation is not compensated by a new degree-ten scalar.
        let mask = 0x003ff8_u32 | 1;
        assert_eq!(mask.count_ones(), 12);
        accumulate(
            &mut c[0],
            ([1, 1, 1], mask ^ 8),
            Z {
                real: 1,
                imaginary: 0,
            },
            p,
        );
        assert_ne!(solve(&l, &c, &b, p).2, 0);
        // A leading mutation in a row without the row's own spinor bit
        // cannot be removed by right wedge from the recovered scalar.
        accumulate(
            &mut l[31],
            ([4, 4, 255], 0x1fff),
            Z {
                real: 1,
                imaginary: 0,
            },
            p,
        );
        assert_ne!(solve(&l, &c, &b, p).1, 0);
    }
}

pub(super) fn actual_column(
    terms: &[RecoupledSourceTerm],
    digest: &str,
    ordinal: usize,
    end: usize,
    out: std::ffi::OsString,
) {
    let tab = primal_covariant_translation_weight_basis();
    let chart = source_charge_inverse();
    let fields = GPU_FX_PRIMES.map(|p| {
        let b = bracket_at(p, &tab);
        assert_eq!(rank_at_nonnull(&b, p), 32);
        let (l, c) = readout(terms, &b, &chart, p);
        let (m, lr, cr, ct) = solve(&l, &c, &b, p);
        assert!(lr + cr > 0);
        serde_json::json!({"prime":p,
          "source_ungauged_leading_rows":l.iter().map(Polynomial::len).sum::<usize>(),
          "source_ungauged_cubic_rows":c.iter().map(Polynomial::len).sum::<usize>(),
          "recovered_scalar_candidate_cells":m,"leading_residual_rows":lr,
          "cubic_residual_rows":cr,"cubic_spinor_trace_residual_rows":ct})
    });
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-physical-x5-uncompressed-scalar-weyl-division-v1",
        "source_sha256":digest,"raw_source_terms":terms.len(),
        "global_column_ordinal":ordinal,"word_end_exclusive":end,"fields":fields,
        "scalar_source_chart_cells_checked":1024,
        "scope":"Exact finite-field evaluation of the scalar-factorization obstruction on this actual source column only. Nonzero residues prove a characteristic-zero obstruction."
    })).unwrap()).unwrap();
}

// Prove characteristic-zero factorization of the rational six-column
// candidate, not just vanishing of a sketch. Bound a common-denominator
// numerator uniformly, then check every canonical row at all three primes.
#[test]
#[ignore = "full six-column exact replay with corrected source maps"]
fn corrected_scalar_candidate_uncompressed_weyl_division() {
    use crate::eleven_dimensional_level16_couplings::CanonicalSparseHighest64;
    use crate::eleven_dimensional_second_momentum_full_fx::{
        FullFxColumnEvent, gpu_column_preflight,
        visit_gpu_column_contribution_events_range_from_handles,
    };
    use num_bigint::BigInt;
    use sha2::{Digest, Sha256};
    use std::path::PathBuf;
    let root = std::env::var_os("ADYNKRA_FK_10001_REFINEMENT_ARCHIVE")
        .map(PathBuf::from)
        .unwrap();
    let maps = std::env::var_os("ADYNKRA_FK_10001_SOURCE_MAPS")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("results/adynkra_11d_second_momentum_full_maps"));
    assert_eq!(
        std::env::var("ADYNKRA_FK_B5_10001_CORRECTED").as_deref(),
        Ok("1")
    );
    let out = std::env::var_os("ADYNKRA_FK_10001_EXACT_SURVIVOR_RECEIPT").unwrap();
    let mut authenticated = BTreeMap::new();
    for file in std::fs::read_dir(root.join("first-cartesian-axis/quartic")).unwrap() {
        let p = file.unwrap().path();
        if p.extension().and_then(|x| x.to_str()) != Some("json") {
            continue;
        }
        let j: serde_json::Value = serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap();
        let c = j["ordinals"][0].as_u64().unwrap() as usize;
        assert!(authenticated.insert(c, j).is_none());
    }
    let chain = [
        (1_usize, 8_i128),
        (2, -4),
        (15, -1),
        (16, 1),
        (17, 1),
        (18, -1),
    ];
    let mut samples = Vec::new();
    let mut combined = rustc_hash::FxHashMap::<u64, i128>::default();
    let mut raw_l1 = BigInt::from(0);
    for (ordinal, scale) in chain {
        let card = &authenticated[&ordinal];
        let pre = gpu_column_preflight(ordinal, &maps).unwrap();
        assert_eq!(card["source_pbw_plan_sha256"], pre.pbw_plan_sha256);
        assert_eq!(card["source_reciprocal_sha256"], pre.reciprocal_map_sha256);
        let mut h = Sha256::new();
        h.update(super::GPU_FX_SCHEMA.as_bytes());
        h.update(b"\0streamed-source-terms-v1\0");
        let mut n = 0_u64;
        let mut weight = 0_u128;
        visit_gpu_column_contribution_events_range_from_handles(
            &pre,
            &maps,
            0,
            pre.pbw_word_count,
            |h| h.lower_for_cpu_reference(&[], &mut 0),
            |h: &CanonicalSparseHighest64, w, max| h.lower_for_cpu_reference(w, max),
            |h, sink| {
                h.visit_terms(sink)?;
                Ok(h.term_count() as u64)
            },
            |event| {
                if let FullFxColumnEvent::Term { term, .. } = event {
                    h.update(term.momentum_pair);
                    h.update([term.free_spinor]);
                    h.update(term.exterior_mask.to_le_bytes());
                    h.update(term.coefficient.to_le_bytes());
                    let x = term
                        .coefficient
                        .checked_mul(scale)
                        .expect("candidate i128 product overflow");
                    weight = weight
                        .checked_add(x.unsigned_abs())
                        .expect("candidate L1 overflow");
                    let key = super::p3_recoupling_key(&term).unwrap();
                    let z = combined.entry(key).or_default();
                    *z = z.checked_add(x).expect("candidate i128 sum overflow");
                    if *z == 0 {
                        combined.remove(&key);
                    }
                    n += 1;
                }
                Ok(())
            },
        )
        .unwrap();
        let mut d = Sha256::new();
        d.update(super::GPU_FX_SCHEMA.as_bytes());
        d.update(b"\0bounded-streamed-source-v1\0");
        d.update((ordinal as u64).to_le_bytes());
        d.update(pre.source_dynkin_label.as_bytes());
        d.update((pre.source_copy as u64).to_le_bytes());
        d.update(n.to_le_bytes());
        d.update(h.finalize());
        let sha = format!("{:x}", d.finalize());
        assert_eq!(card["source_sha256_by_lane"][0], sha);
        assert_eq!(card["raw_terms_by_lane"][0], n);
        raw_l1 += BigInt::from(weight);
        eprintln!(
            "source {ordinal}: authenticated {n} terms, combined support now {}",
            combined.len()
        );
        samples.push(serde_json::json!({"column":ordinal,"coefficient":scale as i64,"terms":n,"source_sha256":sha}));
    }
    let terms = combined
        .into_iter()
        .map(|(k, coefficient)| {
            let m = (k >> 32) as u8;
            RecoupledSourceTerm {
                momentum_pair: [m & 15, m >> 4],
                free_spinor: ((k >> 40) & 31) as u8,
                exterior_mask: k as u32,
                coefficient,
            }
        })
        .collect::<Vec<_>>();
    let chart = source_charge_inverse();
    let tab = primal_covariant_translation_weight_basis();
    let gcd = |mut a: i64, mut b: i64| {
        while b != 0 {
            let v = a % b;
            a = b;
            b = v;
        }
        a
    };
    let dc = chart
        .iter()
        .flatten()
        .flat_map(|z| [*z.re.denom(), *z.im.denom()])
        .fold(1, |a, b| a / gcd(a, b) * b);
    let db = tab
        .iter()
        .flatten()
        .flatten()
        .flat_map(|z| [*(z.re / 2).denom(), *(z.im / 2).denom()])
        .fold(1, |a, b| a / gcd(a, b) * b);
    let size = |z: Q, den: i64| {
        let x = z * q(den);
        assert_eq!((*x.re.denom(), *x.im.denom()), (1, 1));
        x.re.numer().abs() + x.im.numer().abs()
    };
    let uc = chart
        .iter()
        .map(|r| r.iter().map(|&x| size(x, dc)).sum::<i64>())
        .max()
        .unwrap();
    let ub = tab
        .iter()
        .flatten()
        .flatten()
        .map(|&x| size(x / q(2), db))
        .sum::<i64>();
    let modulus = GPU_FX_PRIMES
        .into_iter()
        .map(BigInt::from)
        .product::<BigInt>();
    let bound_u16 = &raw_l1 * BigInt::from(uc) * BigInt::from((52 * db).max(21 * ub));
    assert!(bound_u16 < modulus);
    let fields = GPU_FX_PRIMES.map(|p| {
        let b = bracket_at(p, &tab);
        let (l, c) = readout(&terms, &b, &chart, p);
        let (n, x, y, z) = solve(&l, &c, &b, p);
        serde_json::json!({"prime":p,"multiplier_support":n,
            "leading_residual":x,"cubic_residual":y,"cubic_trace_residual":z})
    });
    let passes = fields
        .iter()
        .all(|v| v["leading_residual"] == 0 && v["cubic_residual"] == 0);
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-corrected-scalar-gauge-candidate-uncompressed-exact-v1",
        "characteristic_zero_factorization":passes,"signed_numerator_bound":bound_u16.to_string(),
        "prime_product":modulus.to_string(),"common_denominator":20*dc*db,
        "raw_weight_sum":raw_l1.to_string(),"combined_terms":terms.len(),
        "source_checks":samples,"fields":fields,
        "scope":"Exact characteristic-zero on the actual highest X5 row. No ordinary Euler or matter quotient claim."
    })).unwrap()).unwrap();
}
