//! Independent exact audit of source-side X2 transport. This module does
//! not assign a physical kernel to the highest-coordinate diagnostics.

use super::{RecoupledSourceTerm, p3_recoupling_key};
use std::collections::BTreeMap;

type Jet = BTreeMap<u64, i128>;
type Weight = [i8; 5];

fn split(key: u64) -> (u8, u8, u8, u32) {
    let m = (key >> 32) as u8;
    ((m & 15), (m >> 4), ((key >> 40) & 31) as u8, key as u32)
}

fn key(a: u8, b: u8, spinor: u8, mask: u32) -> u64 {
    u64::from(mask)
        | (u64::from(a.min(b)) << 32)
        | (u64::from(a.max(b)) << 36)
        | (u64::from(spinor) << 40)
}

fn add(jet: &mut Jet, key: u64, value: i128) -> Result<(), String> {
    if value == 0 {
        return Ok(());
    }
    let entry = jet.entry(key).or_default();
    *entry = entry
        .checked_add(value)
        .ok_or("i128 source addition overflow")?;
    if *entry == 0 {
        jet.remove(&key);
    }
    Ok(())
}

fn spinor_action(s: u8, root: u8, raise: bool) -> Option<u8> {
    if root == 5 {
        return ((s & 1 != 0) == raise).then_some(s ^ 1);
    }
    let right = 4 - root;
    let adjacent = 3 << right;
    let expected = (if raise { 2 } else { 1 }) << right;
    (s & adjacent == expected).then_some(s ^ adjacent)
}

fn vector_action(v: u8, root: u8, raise: bool) -> Option<(u8, i128)> {
    if root == 5 {
        return match (raise, v) {
            (false, 8) | (true, 9) => Some((10, 1)),
            (false, 10) => Some((9, 2)),
            (true, 10) => Some((8, 2)),
            _ => None,
        };
    }
    let high = 2 * (root - 1);
    match (raise, v) {
        (false, v) if v == high => Some((high + 2, 1)),
        (false, v) if v == high + 3 => Some((high + 1, 1)),
        (true, v) if v == high + 2 => Some((high, 1)),
        (true, v) if v == high + 1 => Some((high + 3, 1)),
        _ => None,
    }
}

fn add_scaled(jet: &mut Jet, key: u64, coefficient: i128, factor: i128) -> Result<(), String> {
    add(
        jet,
        key,
        coefficient
            .checked_mul(factor)
            .ok_or("i128 source scale overflow")?,
    )
}

/// Ordered exterior derivation on all four factors of Sym^2(V) ⊗
/// exterior^12(S) ⊗ S. The two momentum factors are not interchangeable
/// shortcuts: both act even when the two input labels coincide.
fn act(jet: &Jet, root: u8, raise: bool) -> Result<Jet, String> {
    if !(1..=5).contains(&root) {
        return Err("invalid root".into());
    }
    let mut answer = Jet::new();
    for (&old, &c) in jet {
        let (a, b, free, mask) = split(old);
        if let Some((next, n)) = vector_action(a, root, raise) {
            add_scaled(&mut answer, key(next, b, free, mask), c, n)?;
        }
        if let Some((next, n)) = vector_action(b, root, raise) {
            add_scaled(&mut answer, key(a, next, free, mask), c, n)?;
        }
        if let Some(next) = spinor_action(free, root, raise) {
            add(&mut answer, key(a, b, next, mask), c)?;
        }
        let mut occupied = mask;
        while occupied != 0 {
            let from = occupied.trailing_zeros() as u8;
            occupied &= occupied - 1;
            let Some(to) = spinor_action(from, root, raise) else {
                continue;
            };
            if mask & (1_u32 << to) != 0 {
                continue;
            }
            let lo = from.min(to);
            let hi = from.max(to);
            let between = ((1_u32 << hi) - 1) ^ ((1_u32 << (lo + 1)) - 1);
            let sign = if (mask & between).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let next = mask ^ ((1_u32 << from) | (1_u32 << to));
            add_scaled(&mut answer, key(a, b, free, next), c, sign)?;
        }
    }
    Ok(answer)
}

fn weight_of_key(key: u64) -> Weight {
    let (a, b, free, mask) = split(key);
    let mut w = [0; 5];
    for v in [a, b] {
        if v != 10 {
            w[usize::from(v / 2)] += if v % 2 == 0 { 2 } else { -2 };
        }
    }
    for s in (0..32).filter(|&s| mask & (1_u32 << s) != 0).chain([free]) {
        for (axis, v) in w.iter_mut().enumerate() {
            *v += if s & (1 << (4 - axis)) == 0 { 1 } else { -1 };
        }
    }
    w
}

fn insert_term(jet: &mut Jet, value: RecoupledSourceTerm) -> Result<(), String> {
    add(jet, p3_recoupling_key(&value)?, value.coefficient)
}

/// Replay an ordinary Weyl projection on a genuine producer column.
/// The null chart p0=1, other axes zero prunes complete PBW words
/// without truncating the coefficient at that evaluation.
pub(super) fn actual_ordinary_weyl_null_slice(
    terms: &[RecoupledSourceTerm],
    digest: &str,
    out: std::ffi::OsString,
) {
    use super::{
        GPU_FX_PRIMES, GaussianResidue as Z, dephase_source_gauge_operators, i128_mod, inverse_mod,
        modular_gauge_entries_from_basis, multiply_mod,
    };
    use crate::eleven_dimensional_bridge::vector_spinor_target_basis_states;
    use crate::eleven_dimensional_physical_curvature::physical_weyl_eq25_readout::highest_ordinary_weyl_routes;
    use num_rational::Ratio;
    let chars = vector_spinor_target_basis_states();
    let ([ordinary, reciprocal], _) = highest_ordinary_weyl_routes();
    let routes = reciprocal
        .into_iter()
        .filter(|t| t.added_momentum == [0, 0])
        .collect::<Vec<_>>();
    assert!(!routes.is_empty());
    let mut highest = Jet::new();
    for &t in terms {
        insert_term(&mut highest, t).unwrap();
    }
    assert!(!highest.is_empty());
    assert!(highest.keys().all(|&k| weight_of_key(k) == [3, 1, 1, 1, 1]));
    for root in 1..=5 {
        assert!(act(&highest, root, true).unwrap().is_empty());
    }
    let pure = |x: &Jet| {
        x.iter()
            .filter(|&(&k, _)| {
                let (a, b, _, _) = split(k);
                a == 0 && b == 0
            })
            .map(|(&k, &v)| (k, v))
            .collect::<Jet>()
    };
    let p0 = pure(&highest);
    let pure_size = p0.len();
    let mut paths = BTreeMap::from([(Vec::<u8>::new(), highest)]);
    let mut filtered = BTreeMap::from([(Vec::<u8>::new(), p0)]);
    let mut target_checked = 0;
    for r in &routes {
        let st = &chars[r.target_ordinal];
        let word = &st.pbw_word_simple_roots;
        // Verify the normalization and direction of the stored PBW word
        // directly on the raw vector-spinor target, not just on its weight.
        let mut ambient = BTreeMap::from([((0_u8, 0_u8), Ratio::from_integer(1))]);
        for &root in word {
            let mut next = BTreeMap::new();
            for (&(v, s), &val) in &ambient {
                if let Some((a, c)) = vector_action(v, root, false) {
                    *next.entry((a, s)).or_insert(Ratio::from_integer(0)) +=
                        val * i64::try_from(c).unwrap();
                }
                if let Some(b) = spinor_action(s, root, false) {
                    *next.entry((v, b)).or_insert(Ratio::from_integer(0)) += val;
                }
            }
            next.retain(|_, c| *c != Ratio::from_integer(0));
            ambient = next;
        }
        let expected = st
            .raw_terms
            .iter()
            .map(|t| {
                (
                    (t.vector_weight_index as u8, t.spinor_weight_index as u8),
                    Ratio::new(t.numerator, t.denominator),
                )
            })
            .collect::<BTreeMap<_, _>>();
        assert_eq!(ambient, expected);
        target_checked += 1;
        for n in 1..=word.len() {
            if !paths.contains_key(&word[..n]) {
                let a = act(&paths[&word[..n - 1]], word[n - 1], false).unwrap();
                assert!(!a.is_empty());
                let b = pure(&act(&filtered[&word[..n - 1]], word[n - 1], false).unwrap());
                assert_eq!(
                    pure(&a),
                    b,
                    "discarding other momentum weights changed a highest momentum coefficient"
                );
                paths.insert(word[..n].to_vec(), a);
                filtered.insert(word[..n].to_vec(), b);
            }
        }
    }
    let primal=crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    let mut gauge = crate::eleven_dimensional_clifford::gauge_form_operator_basis();
    dephase_source_gauge_operators(&mut gauge);
    fn add<K: Ord>(m: &mut BTreeMap<K, Z>, k: K, v: Z, p: u32) {
        let x = m.get(&k).copied().unwrap_or_default().add(v, p);
        if x.is_zero() {
            m.remove(&k);
        } else {
            m.insert(k, x);
        }
    }
    fn cliff(
        mask: u32,
        d: usize,
        left: bool,
        b: &[[Z; 32]; 32],
        mut push: impl FnMut(u32, Z, bool),
    ) {
        let bit = 1_u32 << d;
        let below = (mask & (bit - 1)).count_ones();
        let above = ((mask >> d) & !1).count_ones();
        if mask & bit == 0 {
            push(
                mask | bit,
                Z {
                    real: 1,
                    imaginary: 0,
                },
                (if left { below } else { above }) % 2 == 0,
            );
        }
        let mut m = mask;
        while m != 0 {
            let a = m.trailing_zeros() as usize;
            m &= m - 1;
            let z = b[d][a];
            if z.is_zero() {
                continue;
            }
            let sign = if left {
                (mask & ((1_u32 << a) - 1)).count_ones()
            } else {
                ((mask >> a) & !1).count_ones()
            };
            push(mask ^ (1_u32 << a), z, sign % 2 == 0);
        }
    }
    let evaluations = [("highest-null",0_i64),("cartesian-timelike",-1),("cartesian-spacelike",1)]
        .map(|(slice,p1)| {
    let fields = GPU_FX_PRIMES.map(|p| {
        let q = |r: Ratio<i64>| {
            multiply_mod(
                i128_mod(i128::from(*r.numer()), p),
                inverse_mod(i128_mod(i128::from(*r.denom()), p), p),
                p,
            )
        };
        let b: [[_; 32]; 32] = std::array::from_fn(|a| {
            std::array::from_fn(|v| {
                let x = primal[0][a][v]+primal[1][a][v]*Ratio::from_integer(p1);
                Z {
                    real: q(x.re / 2),
                    imaginary: q(x.im / 2),
                }
            })
        });
        let neg = |z: Z, s: bool| if s { z } else { z.negate(p) };
        let forms = modular_gauge_entries_from_basis(p, &gauge).unwrap();
        let mut geo = BTreeMap::new();
        let mut rhs = BTreeMap::new();
        for route in &routes {
            let word = &chars[route.target_ordinal].pbw_word_simple_roots;
            let c = Z {
                real: q(route.value.real),
                imaginary: q(route.value.imaginary),
            };
            let jet=if p1==0 {&filtered[word]} else {&paths[word]};
            for (&key, &v) in jet {
                let (ma,mb,free,m) = split(key);
                let at=|i| match i {0=>1_i64,1=>p1,_=>0};
                let factor=at(ma)*at(mb);
                if factor==0 {continue;}
                let a = c.scale(i128_mod(i128::from(factor),p),p)
                    .scale(i128_mod(v, p), p);
                cliff(m, route.derivative, true, &b, |w, z, s| {
                    add(&mut geo, (free, w), neg(a.multiply(z, p), s), p);
                });
                for g in &forms[5 * 32 + usize::from(free)] {
                    let x = a.multiply(g.coefficient, p);
                    cliff(m, usize::from(g.derivative_spinor), false, &b, |u, y, s| {
                        cliff(u, route.derivative, true, &b, |w, z, t| {
                            add(&mut rhs, w, neg(x.multiply(y, p).multiply(z, p), s == t), p);
                        });
                    });
                }
            }
        }
        let mut lhs = BTreeMap::new();
        for (&(free, m), &a) in &geo {
            for g in &forms[5 * 32 + usize::from(free)] {
                let x = a.multiply(g.coefficient, p);
                cliff(m, usize::from(g.derivative_spinor), false, &b, |w, z, s| {
                    add(&mut lhs, w, neg(x.multiply(z, p), s), p);
                });
            }
        }
        assert_eq!(rhs, lhs, "ordinary Weyl/G5 paths disagree");
        let mut hash = sha2::Sha256::new();
        let mut band = [0, 0, 0];
        for (m, z) in lhs {
            use sha2::Digest;
            band[((14 - m.count_ones()) / 2) as usize] += 1;
            hash.update(m.to_le_bytes());
            hash.update(z.real.to_le_bytes());
            hash.update(z.imaginary.to_le_bytes());
        }
        use sha2::Digest;
        serde_json::json!({"prime":p,"ungauged_Weyl_rows":geo.len(),
            "nonzero_G5_rows_by_exterior_degree_14_12_10":band,
            "exact_slice_gaussian_rows_sha256":format!("{:x}",hash.finalize())})
    });
    serde_json::json!({"slice":slice,"p0":1,"p1":p1,"all_other_momenta_zero":true,"fields":fields})
    });
    std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
        "schema":"11d-ordinary-weyl-slices-actual-source-g5-v2",
        "source_sha256":digest,"raw_source_terms":terms.len(),"highest_p0_squared_terms":pure_size,
        "ordinary_full_route_count":ordinary.len(),"reciprocal_p0_compatible_route_count":routes.len(),
        "raw_target_PBW_normalizations_checked":target_checked,"intermediate_source_PBW_prefixes":paths.len(),
        "evaluations":evaluations,
        "scope":"Exact necessary ordinary Weyl/G5 tests at three momentum charts on one actual A column. No X5 hook and no full family rank."
    })).unwrap()).unwrap();
}

pub(super) fn actual_x5_polarity(terms: &[RecoupledSourceTerm]) -> serde_json::Value {
    use crate::eleven_dimensional_physical_curvature::physical_highest_hook_readout::physical_x5_highest_binding;
    let readout=physical_x5_highest_binding().unwrap();
    assert_eq!(readout.target_terms[0].derivative,0);
    let mut highest=Jet::new();
    for &t in terms {insert_term(&mut highest,t).unwrap();}
    assert!(!highest.is_empty());
    assert!(highest.keys().all(|&k| weight_of_key(k)==[3,1,1,1,1]));
    for root in 1..=5 {assert!(act(&highest,root,true).unwrap().is_empty());}
    // The actual row is D_0 times the highest target jet, NOT the
    // coefficient covector on that same highest operator module.
    for root in 1..=5 { assert_eq!(spinor_action(0,root,true),None); }
    let mut path=vec![1_u8];
    path.extend([2,3,4,5,5,4,3,2,1]);
    let mut seen=std::collections::BTreeSet::from([1_u8]);
    let mut v=1;
    let mut coefficient=1;
    for &root in &path {
        let (next,c)=vector_action(v,root,true).unwrap();
        assert!(seen.insert(next));
        coefficient*=c;
        v=next;
    }
    assert_eq!((seen.len(),v),(11,0));
    assert!((1..=5).all(|r| vector_action(0,r,true).is_none()));
    serde_json::json!({
        "source_jet_nonzero_terms":highest.len(),
        "source_jet_doubled_weight":[3,1,1,1,1],
        "readout_derivative":0,
        "ungauged_row_doubled_weight":[4,2,2,2,2],
        "raising_equations_zero_per_factor":5,
        "cartesian_vector_seed":"-u0+u1",
        "positive_root_vector_seed_rank":seen.len(),
        "positive_root_vector_word":path,
        "coefficient_on_final_u0":coefficient as i64,
    })
}

type X2Branch = (usize, usize, i64, Jet);

fn verify_x2_eight_state_transport(highest: Jet) -> Result<Vec<X2Branch>, String> {
    use crate::eleven_dimensional_bridge::vector_spinor_target_basis_states;
    use crate::eleven_dimensional_physical_curvature::physical_highest_hook_readout::highest_hook_readout;
    let rows = highest_hook_readout(2)?.target_terms;
    let states = vector_spinor_target_basis_states();
    if highest.is_empty() || highest.keys().any(|&k| weight_of_key(k) != [3, 1, 1, 1, 1]) {
        return Err("recoupled source does not carry the required highest weight".into());
    }
    for root in 1..=5 {
        if !act(&highest, root, true)?.is_empty() {
            return Err(format!(
                "recoupled source highest raising residual at root {root}"
            ));
        }
    }
    let mut paths = BTreeMap::from([(Vec::<u8>::new(), highest)]);
    let mut by_spinor = BTreeMap::new();
    for row in &rows {
        let state = &states[row.target_ordinal];
        let word = &state.pbw_word_simple_roots;
        for size in 1..=word.len() {
            if !paths.contains_key(&word[..size]) {
                let lowered = act(&paths[&word[..size - 1]], word[size - 1], false)?;
                paths.insert(word[..size].to_vec(), lowered);
            }
        }
        let jet = &paths[word];
        if jet.is_empty()
            || jet
                .keys()
                .any(|&k| weight_of_key(k) != state.doubled_weight)
        {
            return Err(format!(
                "transported source weight mismatch at {}",
                state.ordinal
            ));
        }
        by_spinor.insert(
            state.raw_terms[0].spinor_weight_index as u8,
            (state.ordinal, jet.len(), word),
        );
    }
    let mut checked = 0;
    let mut nonzero_edges = 0;
    for (&spinor, &(ordinal, _, word)) in &by_spinor {
        for root in 3..=5 {
            for raise in [false, true] {
                let acted = act(&paths[word], root, raise)?;
                if let Some(next) = spinor_action(spinor, root, raise) {
                    if acted != paths[by_spinor[&next].2] {
                        return Err(format!(
                            "alternate route mismatch at {ordinal}, root {root}, raise {raise}"
                        ));
                    }
                    nonzero_edges += 1;
                } else if !acted.is_empty() {
                    return Err(format!(
                        "boundary residual at {ordinal}, root {root}, raise {raise}"
                    ));
                }
                checked += 1;
            }
        }
    }
    eprintln!(
        "X2 source transport: {checked} edges, {nonzero_edges} nonzero, all exact; states = {by_spinor:?}"
    );
    rows.into_iter()
        .map(|row| {
            let coeff = &row.coefficient;
            if *coeff.real.numer() != 0
                || *coeff.imaginary.denom() != 8
                || coeff.imaginary.numer().unsigned_abs() != 1
            {
                return Err("unexpected X2 readout coefficient".into());
            }
            let word = &states[row.target_ordinal].pbw_word_simple_roots;
            let jet = paths.remove(word).ok_or("missing exact X2 branch")?;
            Ok((
                row.target_ordinal,
                row.derivative,
                *coeff.imaginary.numer(),
                jet,
            ))
        })
        .collect()
}

#[cfg(feature = "fk-primal-p3")]
fn replay_cuda_x2_projection(branches: &[X2Branch]) -> Result<(), String> {
    use super::p3_weyl_hook_response::{
        accumulate_primal_cubic_hook, cubic_hook_sketch_assignment,
    };
    use super::p3_weyl_stream::{CudaStream, Symbol};
    use super::{
        GPU_FX_PRIMES, GaussianResidue, GpuFxColumnInput, ModularFxStaticData,
        accumulate_column_cpu, i128_mod, inverse_mod,
    };
    use sha2::{Digest, Sha256};

    let symbols = [Symbol::Leading, Symbol::Cubic];
    let mut gpu = symbols.map(|s| vec![GaussianResidue::zero(); 3 * s.rows()]);
    let mut independent = symbols.map(|s| vec![GaussianResidue::zero(); s.rows()]);
    let mut milliseconds = [0.0_f64; 2];
    for &(_, derivative, sign, ref jet) in branches {
        let unit = |prime, divisor| {
            let x = inverse_mod(divisor, prime);
            GaussianResidue {
                real: 0,
                imaginary: if sign > 0 { x } else { prime - x },
            }
        };
        let coefficients = GPU_FX_PRIMES
            .iter()
            .map(|&prime| {
                ModularFxStaticData::build_sparse_physical_readout(
                    prime,
                    0,
                    derivative as u8,
                    unit(prime, 64),
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        for (i, symbol) in symbols.into_iter().enumerate() {
            let plan = symbol.build(&coefficients[0])?;
            for d in &coefficients[1..] {
                if plan != symbol.build(d)? {
                    return Err("X2 compact plan has inconsistent lifts".into());
                }
            }
            let mut context = CudaStream::new(&plan, symbol, 0, 1, 16_384, 128 << 20)?;
            let mut keys = Vec::with_capacity(16_384);
            let mut residues = Vec::with_capacity(3 * 16_384);
            for (&key, &value) in jet {
                keys.push(key);
                for prime in GPU_FX_PRIMES {
                    residues
                        .push((u64::from(i128_mod(value, prime)) * 8 % u64::from(prime)) as u32);
                }
                if keys.len() == 16_384 {
                    milliseconds[i] += f64::from(context.push(&keys, &residues)?);
                    keys.clear();
                    residues.clear();
                }
            }
            milliseconds[i] += f64::from(context.push(&keys, &residues)?);
            for (slot, chunk) in context.read()?.chunks_exact(symbol.rows()).enumerate() {
                let start = slot * symbol.rows();
                for (total, &v) in gpu[i][start..start + symbol.rows()].iter_mut().zip(chunk) {
                    *total = total.add(v, GPU_FX_PRIMES[slot]);
                }
            }
        }

        let prime = GPU_FX_PRIMES[0];
        let literal = ModularFxStaticData::build_sparse_physical_readout(
            prime,
            0,
            derivative as u8,
            unit(prime, 8),
        )?;
        let terms = jet
            .iter()
            .map(|(&key, &coefficient)| {
                let (a, b, free, mask) = split(key);
                RecoupledSourceTerm {
                    momentum_pair: [a, b],
                    free_spinor: free,
                    exterior_mask: mask,
                    coefficient,
                }
            })
            .collect::<Vec<_>>();
        for (row, value) in accumulate_primal_cubic_hook(&literal, &terms)? {
            let (at, sign) = cubic_hook_sketch_assignment(row)?;
            let value = if sign < 0 { value.negate(prime) } else { value };
            independent[1][at] = independent[1][at].add(value, prime);
        }
        let input = GpuFxColumnInput {
            global_ordinal: 0,
            source_label: "physical post-hook X2".into(),
            source_copy: 1,
            terms,
            raising_residuals: [0; 5],
        };
        let computed = accumulate_column_cpu(&literal, &input)?;
        for (total, value) in independent[0].iter_mut().zip(computed.rows) {
            *total = total.add(value, prime);
        }
    }
    for (i, symbol) in symbols.into_iter().enumerate() {
        if independent[i] != gpu[i][..symbol.rows()] {
            return Err(format!("X2 GPU vs exact reference mismatch in block {i}"));
        }
        let mut hashes = Vec::new();
        let mut nonzero = Vec::new();
        for chunk in gpu[i].chunks_exact(symbol.rows()) {
            let mut hash = Sha256::new();
            for v in chunk {
                hash.update(v.real.to_le_bytes());
                hash.update(v.imaginary.to_le_bytes());
            }
            hashes.push(format!("{:x}", hash.finalize()));
            nonzero.push(chunk.iter().filter(|v| !v.is_zero()).count());
        }
        eprintln!(
            "post-hook X2: block={i} compared_rows={} nonzero={nonzero:?} sha256={hashes:?} cuda_ms={}",
            symbol.rows(),
            milliseconds[i]
        );
    }
    Ok(())
}

#[test]
fn x2_source_transport_counts_symmetric_multiplicity_and_exterior_signs() {
    let mask = 0b1111_1111_1111_u32;
    let start = Jet::from([(key(8, 8, 0, mask), 1)]);
    let result = act(&start, 5, false).unwrap();
    assert_eq!(result[&key(8, 10, 0, mask)], 2);
    assert_eq!(result[&key(8, 8, 1, mask)], 1);
    // Root 3 moves spinor 2 to 4 across the occupied bit 3.
    let mask = (0xfff0_0000_u32 | (1 << 2) | (1 << 3)) ^ (1 << 21) ^ (1 << 22);
    assert_eq!(mask.count_ones(), 12);
    let start = Jet::from([(key(0, 0, 0, mask), 1)]);
    let result = act(&start, 3, false).unwrap();
    assert_eq!(result[&key(0, 0, 0, mask ^ (1 << 2) ^ (1 << 4))], -1);
}

#[test]
fn vector_seed_cyclicity_under_highest_x5_covector_stabilizer() {
    use crate::eleven_dimensional_b5_majorana_target_join::exact_target_join;
    use crate::eleven_dimensional_physical_curvature::physical_highest_hook_readout::highest_hook_readout;
    use num_complex::Complex;
    use num_rational::Ratio;
    type Q = Complex<Ratio<i64>>;
    fn q(r: i64, i: i64) -> Q {
        Complex::new(Ratio::from_integer(r), Ratio::from_integer(i))
    }
    fn nonzero(v: &[Q; 11], pivots: &mut [Option<[Q; 11]>; 11]) -> bool {
        let mut a = *v;
        for j in 0..11 {
            if a[j] == q(0, 0) {
                continue;
            }
            let x = a[j];
            if let Some(b) = pivots[j] {
                for k in j..11 {
                    a[k] -= x * b[k];
                }
            } else {
                for k in j..11 {
                    a[k] /= x;
                }
                pivots[j] = Some(a);
                return true;
            }
        }
        false
    }

    let h = highest_hook_readout(5).unwrap();
    assert_eq!(h.target_terms.len(), 1);
    // Twice rho and lambda+rho for B5 lambda=(2,1,1,1,1).
    let rho = [9_i64, 7, 5, 3, 1];
    let shifted = [13_i64, 9, 7, 5, 3];
    let mut hook_dim = Ratio::from_integer(1);
    for i in 0..5 {
        hook_dim *= Ratio::new(shifted[i], rho[i]);
        for j in i + 1..5 {
            hook_dim *= Ratio::new(shifted[i] - shifted[j], rho[i] - rho[j]);
            hook_dim *= Ratio::new(shifted[i] + shifted[j], rho[i] + rho[j]);
        }
    }
    assert_eq!(hook_dim, Ratio::from_integer(5082 - 462 - 330));
    // Independently check the entire ambient 5-form-vector space. In
    // B5 coordinates rho5 selects the positive maximal isotropic 5-form
    // and positive first weight in the vector factor.
    let target_form = (1 << 0) | (1 << 2) | (1 << 4) | (1 << 6) | (1 << 8);
    let mut annihilation = Vec::new();
    let mut is_stabilizer = Vec::new();
    for root in 1..=5 {
        for raise in [false, true] {
            let mut cells = 0;
            let mut hits = 0;
            for mask in (0..1u16 << 11).filter(|m| m.count_ones() == 5) {
                for v in 0..11 {
                    let mut coefficient = 0_i128;
                    if mask == target_form {
                        if let Some((0, c)) = vector_action(v, root, raise) {
                            coefficient += c;
                        }
                    }
                    if v == 0 {
                        for old in 0..11 {
                            if mask & (1 << old) == 0 {
                                continue;
                            }
                            if let Some((new, c)) = vector_action(old, root, raise) {
                                if mask & (1 << new) != 0
                                    || mask ^ ((1 << old) | (1 << new)) != target_form
                                {
                                    continue;
                                }
                                let lo = old.min(new);
                                let hi = old.max(new);
                                let between = ((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1);
                                coefficient += if (mask & between).count_ones() % 2 == 0 {
                                    c
                                } else {
                                    -c
                                };
                            }
                        }
                    }
                    cells += 1;
                    hits += usize::from(coefficient != 0);
                }
            }
            assert_eq!(cells, 5082);
            if !raise {
                assert_eq!(hits, 0);
            }
            if hits == 0 {
                is_stabilizer.push((root, raise));
            }
            annihilation
                .push(serde_json::json!({"root":root,"raise":raise,"cells":cells,"nonzero":hits}));
        }
    }

    let join = exact_target_join();
    // Invert the LOWER Lorentz chart on the actual i e0 gamma coefficient.
    let seed: [Q; 11] = std::array::from_fn(|v| q(0, -1) * join.lorentz_to_upper_vector[v][0]);
    assert_eq!(
        seed,
        std::array::from_fn(|v| q(
            match v {
                0 => -1,
                1 => 1,
                _ => 0,
            },
            0
        ))
    );
    let mut pivots = [None; 11];
    assert!(nonzero(&seed, &mut pivots));
    let mut cycles = vec![(Vec::new(), seed)];
    let mut at = 0;
    while at < cycles.len() {
        let (w, x) = cycles[at].clone();
        for &(root, raise) in &is_stabilizer {
            let mut y = [q(0, 0); 11];
            for (s, v) in x.into_iter().enumerate() {
                if v == q(0, 0) {
                    continue;
                }
                if let Some((t, z)) = vector_action(s as u8, root, raise) {
                    y[usize::from(t)] += v * q(i64::try_from(z).unwrap(), 0);
                }
            }
            if nonzero(&y, &mut pivots) {
                let mut next = w.clone();
                next.push((root, raise));
                cycles.push((next, y));
            }
        }
        at += 1;
    }
    let pack = |v: [Q; 11]| v.map(|z| [*z.re.numer(), *z.re.denom(), *z.im.numer(), *z.im.denom()]);
    assert_eq!(cycles.len(), 11);
    eprintln!(
        "highest X5 stabilizer seed={:?}, cyclic rank {}",
        pack(seed),
        cycles.len()
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_G1_CYCLIC_RECEIPT") {
        std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-highest-X5-vector-seed-stabilizer-cyclicity-v3",
            "parameter_seed_in_B5_basis":pack(seed),
            "covector_ambient_dimension":5082,"covector_stabilizer_tests":annihilation,
            "tracefree_hook_weyl_dimension":hook_dim.to_integer(),
            "stabilizer_cyclic_rank":cycles.len(),
            "independent_parameter_words":cycles.into_iter().map(|(w,v)|
                serde_json::json!({"word":w,"parameter":pack(v)})).collect::<Vec<_>>(),
            "restriction":"The statement is about a complete unsketched response, conditional on equivariance of the source operator."
        })).unwrap()).unwrap();
    }
}

#[test]
fn physical_x5_highest_form_gauge_seeds_have_correct_pinned_chevalley_weights() {
    use super::physical_x5_form_gauge_seeds;
    use num_complex::Complex;
    use num_rational::Ratio;
    let zero = Complex::new(Ratio::from_integer(0_i64), Ratio::from_integer(0));
    let seeds = physical_x5_form_gauge_seeds(false);
    let mut counts = Vec::with_capacity(6);
    assert_eq!(seeds.len(), 6);
    for (degree, matrix) in seeds.iter().enumerate() {
        let mut count = 0;
        for (free, row) in matrix.iter().enumerate() {
            for (derivative, &value) in row.iter().enumerate() {
                if value == zero {
                    continue;
                }
                count += 1;
                for h in 0..5 {
                    let bit = 1 << (4 - h);
                    let d = i32::from(derivative & bit == 0) - i32::from(free & bit == 0);
                    assert_eq!(d, i32::from(h < degree), "degree {degree} weight {h}");
                }
            }
        }
        assert!(count > 0);
        counts.push(count);
        for root in 1..=5 {
            let mut commutator = [[zero; 32]; 32];
            for (free, row) in matrix.iter().enumerate() {
                for (derivative, &value) in row.iter().enumerate() {
                    if value == zero {
                        continue;
                    }
                    if let Some(next) = spinor_action(derivative as u8, root, true) {
                        commutator[free][usize::from(next)] += value;
                    }
                    if let Some(predecessor) = spinor_action(free as u8, root, false) {
                        commutator[usize::from(predecessor)][derivative] -= value;
                    }
                }
            }
            assert!(
                commutator.iter().flatten().all(|&z| z == zero),
                "degree {degree} E{root}"
            );
        }
    }
    assert_eq!(counts, [32, 16, 8, 4, 2, 1]);
    if let Some(out) = std::env::var_os("ADYNKRA_FK_HIGHEST_GAUGE_RECEIPT") {
        let rows = seeds
            .iter()
            .map(|matrix| {
                matrix
                    .iter()
                    .enumerate()
                    .flat_map(|(a, row)| {
                        row.iter()
                            .enumerate()
                            .filter(|(_, z)| **z != zero)
                            .map(move |(b, z)| {
                                serde_json::json!([
                                    a,
                                    b,
                                    *z.re.numer(),
                                    *z.re.denom(),
                                    *z.im.numer(),
                                    *z.im.denom()
                                ])
                            })
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-primal-highest-form-gauge-seeds-v1",
            "nonzero_cells_by_degree":counts,
            "raising_generators_checked_per_seed":5,
            "matrix_rows_by_degree":rows,
            "entry_order":["free","derivative","real_numerator","real_denominator","imaginary_numerator","imaginary_denominator"]
        })).unwrap()).unwrap();
    }
}

#[test]
fn physical_x5_transverse_factors_match_abstract_gamma_and_slot_orientation() {
    use crate::eleven_dimensional_abstract_clifford_join::solved_target_gamma_matrices;
    use num_complex::Complex;
    use num_rational::Ratio;
    let q = |n| Ratio::from_integer(n);
    let factors = super::physical_x5_transverse_source_factors(false);
    let gamma = solved_target_gamma_matrices();
    assert_eq!(factors.len(), 6);
    for (slot, (_, _, matrix)) in factors.into_iter().enumerate() {
        for free in 0..32 {
            for derivative in 0..32 {
                let expected = match slot {
                    0 => gamma[0][derivative][free],
                    1 => -gamma[2][derivative][free],
                    _ => q(0),
                };
                assert_eq!(
                    matrix[free][derivative],
                    Complex::new(expected, q(0)),
                    "slot {slot}, free {free}, derivative {derivative}"
                );
            }
        }
    }
}

#[test]
fn physical_x5_lowest_seeds_match_lowering_and_transverse_factors() {
    use crate::eleven_dimensional_abstract_clifford_join::solved_target_gamma_matrices;
    use num_complex::Complex;
    use num_rational::Ratio;
    let zero = Complex::new(Ratio::from_integer(0_i64), Ratio::from_integer(0));
    let seeds=super::physical_x5_form_gauge_seeds(true);
    let gamma=solved_target_gamma_matrices();
    let factors=super::physical_x5_transverse_source_factors(true);
    let mut counts=Vec::new();
    for (degree,matrix) in seeds.iter().enumerate() {
        let mut n=0;
        for free in 0..32 {
            for derivative in 0..32 {
                if matrix[free][derivative]==zero {continue;}
                n+=1;
                for h in 0..5 {
                    let bit=1<<(4-h);
                    let d=i32::from(derivative&bit==0)-i32::from(free&bit==0);
                    assert_eq!(d,-i32::from(h<degree));
                }
            }
        }
        counts.push(n);
        for root in 1..=5 {
            let mut commutator=[[zero;32];32];
            for (a,row) in matrix.iter().enumerate() {
                for (b,&x) in row.iter().enumerate() {
                    if x==zero {continue;}
                    if let Some(to)=spinor_action(b as u8,root,false) {
                        commutator[a][usize::from(to)]+=x;
                    }
                    if let Some(from)=spinor_action(a as u8,root,true) {
                        commutator[usize::from(from)][b]-=x;
                    }
                }
            }
            assert!(commutator.iter().flatten().all(|&z| z==zero));
        }
    }
    assert_eq!(counts,[32,16,8,4,2,1]);
    for (slot,(_,_,matrix)) in factors.into_iter().enumerate() {
        for a in 0..32 {
            for b in 0..32 {
                let expected=match slot {
                    0=>gamma[1][b][a],
                    1=>-gamma[3][b][a],
                    _=>Ratio::from_integer(0),
                };
                assert_eq!(matrix[a][b],Complex::new(expected,Ratio::from_integer(0)));
            }
        }
    }
}

#[cfg(feature = "fk-primal-p3")]
#[test]
#[ignore = "GPU source replay using the certified full map inventory"]
fn x2_source_transport_matches_all_edges_on_certified_column_zero() {
    use super::cuda_backend::PersistentGroupLaneAdapter;
    use crate::second_momentum_gpu_group::{GroupRuntimeIdentity, prepare_full_cuda_column_group};
    use sha2::{Digest, Sha256};
    let path = std::env::var_os("ADYNKRA_FK_CERTIFIED_MAPS").unwrap();
    let maps = std::path::Path::new(&path);
    let plan = prepare_full_cuda_column_group(
        &[0],
        maps,
        GroupRuntimeIdentity {
            prime: super::GPU_FX_PRIMES[0],
            static_semantic_sha256: "a".repeat(64),
            flat_plan_sha256: "b".repeat(64),
        },
    )
    .unwrap();
    let gpu =
        PersistentGroupLaneAdapter::new(&plan, 0, 2 << 30, 128 << 20, 32768, Some(maps)).unwrap();
    let mut count = 0_u64;
    let mut hash = Sha256::new();
    hash.update(super::GPU_FX_SCHEMA.as_bytes());
    hash.update(b"\0streamed-source-terms-v1\0");
    let mut jet = Jet::new();
    for word in 0..plan.pbw_word_count {
        gpu.run_lane_word(
            0,
            plan.ordered_local_ordinals[0],
            0,
            plan.ordered_source_copies[0],
            word,
            &mut |term| {
                count += 1;
                hash.update(term.momentum_pair);
                hash.update([term.free_spinor]);
                hash.update(term.exterior_mask.to_le_bytes());
                hash.update(term.coefficient.to_le_bytes());
                insert_term(&mut jet, term)
            },
        )
        .unwrap();
    }
    let mut outer = Sha256::new();
    outer.update(super::GPU_FX_SCHEMA.as_bytes());
    outer.update(b"\0bounded-streamed-source-v1\0");
    outer.update(0_u64.to_le_bytes());
    outer.update(plan.source_dynkin_label.as_bytes());
    outer.update((plan.ordered_source_copies[0] as u64).to_le_bytes());
    outer.update(count.to_le_bytes());
    outer.update(hash.finalize());
    assert_eq!(count, 48048);
    assert_eq!(
        format!("{:x}", outer.finalize()),
        "8830c206732b508c7f9ac6342a8f39e2fffc50c022151c32b8dfa4e1d151d00b"
    );
    let rows = verify_x2_eight_state_transport(jet).unwrap();
    if std::env::var_os("ADYNKRA_X2_GPU_READOUT").is_some_and(|s| s == "1") {
        replay_cuda_x2_projection(&rows).unwrap();
    }
}

#[test]
#[ignore = "requires the six authenticated corrected source exports"]
fn corrected_scalar_candidate_uncompressed_actual_x2() {
    use sha2::{Digest, Sha256};
    use std::io::{BufWriter, Write};
    use std::path::PathBuf;
    let root = PathBuf::from(std::env::var_os("ADYNKRA_FK_X2_CORRECTED_SOURCES").unwrap());
    let proof = std::fs::read(std::env::var_os("ADYNKRA_FK_X2_X5_SOURCE_RECEIPT").unwrap()).unwrap();
    let j: serde_json::Value = serde_json::from_slice(&proof).unwrap();
    assert_eq!(j["schema"],"11d-corrected-scalar-gauge-candidate-uncompressed-exact-v1");
    assert_eq!(j["characteristic_zero_factorization"],true);
    let layout = [(1,"00100",8_i128),(2,"00010",-4),(15,"00100",-1),
                  (16,"00100",1),(17,"00010",1),(18,"00010",-1)];
    let records=j["source_checks"].as_array().unwrap();
    assert_eq!(records.len(),layout.len());
    let mut highest=Jet::new();
    let mut source_records=Vec::new();
    for ((ordinal,label,weight), old) in layout.into_iter().zip(records) {
        assert_eq!(old["column"],ordinal);
        assert_eq!(old["coefficient"],weight as i64);
        let raw=std::fs::read(root.join(format!("exact-source-column-{ordinal:02}.bin"))).unwrap();
        let n=old["terms"].as_u64().unwrap();
        assert_eq!(raw.len() as u64,n*23);
        let mut inner=Sha256::new();
        inner.update(super::GPU_FX_SCHEMA.as_bytes());
        inner.update(b"\0streamed-source-terms-v1\0");
        inner.update(&raw);
        let mut outer=Sha256::new();
        outer.update(super::GPU_FX_SCHEMA.as_bytes());
        outer.update(b"\0bounded-streamed-source-v1\0");
        outer.update(u64::try_from(ordinal).unwrap().to_le_bytes());
        outer.update(label.as_bytes());
        outer.update(1_u64.to_le_bytes());
        outer.update(n.to_le_bytes());
        outer.update(inner.finalize());
        assert_eq!(format!("{:x}",outer.finalize()),old["source_sha256"].as_str().unwrap());
        source_records.push(serde_json::json!({"column":ordinal,"weight":weight as i64,
            "terms":n,"ordered_source_sha256":old["source_sha256"],"raw_sha256":format!("{:x}",Sha256::digest(&raw))}));
        for row in raw.chunks_exact(23) {
            let mask=u32::from_le_bytes(row[3..7].try_into().unwrap());
            let value=i128::from_le_bytes(row[7..23].try_into().unwrap());
            assert!(row[0]<=row[1] && row[1]<11 && row[2]<32 && mask.count_ones()==12 && value!=0);
            add_scaled(&mut highest,key(row[0],row[1],row[2],mask),value,weight).unwrap();
        }
        eprintln!("X2 source {ordinal}: authenticated {n} terms, combined support {}",highest.len());
    }
    assert_eq!(Some(highest.len() as u64),j["combined_terms"].as_u64());
    let frame=super::p3_x5_scalar_division::frame_highest_exterior_scalar_test(&highest);
    eprintln!("Frame highest exterior residuals: {}",frame["fields"]);
    let branches=verify_x2_eight_state_transport(highest).unwrap();
    let export=std::env::var_os("ADYNKRA_FK_X2_ROUTE_EXPORT").map(PathBuf::from);
    if let Some(path)=&export { std::fs::create_dir_all(path).unwrap(); }
    let routes=branches.iter().map(|&(t,f,w,ref jet)| {
        assert_eq!([1,-1,1,-1,-1,1,-1,1][f],w);
        let mut output=export.as_ref().map(|path| BufWriter::new(
            std::fs::File::create(path.join(format!("route-{f}.bin"))).unwrap()));
        let mut digest=Sha256::new();
        for (&k,&value) in jet {
            let (a,b,s,mask)=split(k);
            let mut row=[0u8;23];
            row[..3].copy_from_slice(&[a,b,s]);
            row[3..7].copy_from_slice(&mask.to_le_bytes());
            row[7..].copy_from_slice(&value.to_le_bytes());
            digest.update(row);
            if let Some(stream)=&mut output { stream.write_all(&row).unwrap(); }
        }
        if let Some(stream)=&mut output { stream.flush().unwrap(); }
        serde_json::json!({"target":t,"D":f,"numerator_of_i_over_8":w,
            "transported_terms":jet.len(),"sha256":format!("{:x}",digest.finalize())})
    }).collect::<Vec<_>>();
    let mut result=super::p3_x5_scalar_division::x2_uncompressed_division(&branches);
    result["readout_routes"]=serde_json::json!(routes);
    result["source_transcripts"]=serde_json::json!(source_records);
    result["X5_source_receipt_sha256"]=serde_json::json!(format!("{:x}",Sha256::digest(&proof)));
    result["frame_highest_exterior_test"]=frame;
    result["scope"]=serde_json::json!("Full unsketched actual highest X2 row of the sole corrected X5 scalar candidate. Not the ordinary physical bridge or the axis-retained production profile.");
    let out=std::env::var_os("ADYNKRA_FK_X2_EXACT_RECEIPT").unwrap();
    std::fs::write(out,serde_json::to_vec_pretty(&result).unwrap()).unwrap();
}
