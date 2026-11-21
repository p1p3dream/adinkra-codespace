//! Double-contraction band of the bounded, even Weyl response.
//!
//! The convention is the same as the leading/cubic stream: -D_f A D_g
//! with an ascending right-wedge representation. It has exactly three
//! bands, ending with -c_f c_g A at p^4 D^10 for A of type p^2 D^12.
//! This module is a low-volume exact oracle and compact plan builder.
//! It is not called by the existing CUDA worker.

use std::collections::BTreeMap;

use super::{
    GAUGE_DEGREE_COUNT, GaussianResidue, ModularFxStaticData, RecoupledSourceTerm, i128_mod,
    p3_weyl_hook_response::BracketTable,
};
use crate::eleven_dimensional_level16_couplings::right_contraction_sign;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct QuarticHookRow {
    pub gauge_degree: u8,
    pub momentum: [u8; 4],
    pub sector: u8,
    pub output_coordinate: u16,
    pub exterior_mask: u32,
}

pub(crate) const QUARTIC_MONOMIAL_COUNT: usize = 1001;
pub(crate) const QUARTIC_HOOK_SKETCH_ROWS: usize = GAUGE_DEGREE_COUNT * QUARTIC_MONOMIAL_COUNT * 32;
pub(super) const QUARTIC_INTEGER_DENOMINATOR: u32 = 32; // includes the stream's 1/8 row
const QUARTIC_SKETCH_SALT: u64 = 0x9a2d_34c7_0041_d15b;

pub(crate) fn quartic_hook_sketch_assignment(row: QuarticHookRow) -> Result<(usize, i8), String> {
    let k = quartic_ordinal(row.momentum).ok_or("invalid quartic momentum")?;
    if usize::from(row.gauge_degree) >= GAUGE_DEGREE_COUNT
        || row.sector != 1
        || row.output_coordinate != 0
        || row.exterior_mask.count_ones() != 10
    {
        return Err("quartic sketch accepts only the selected highest X5 row".into());
    }
    let base = usize::from(row.gauge_degree) * QUARTIC_MONOMIAL_COUNT + k;
    let mut h = u64::from(row.exterior_mask) ^ QUARTIC_SKETCH_SALT ^ ((base as u64) << 32);
    h = (h ^ (h >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    h = (h ^ (h >> 27)).wrapping_mul(0x94d049bb133111eb);
    h ^= h >> 31;
    Ok((
        base * 32 + (h as usize & 31),
        if h >> 63 == 0 { 1 } else { -1 },
    ))
}

#[cfg(feature = "fk-primal-p3")]
pub(super) fn build_primal_quartic_sketch_plan(
    data: &ModularFxStaticData,
) -> Result<super::p3_weyl_hook_response::CubicSketchPlan, String> {
    use super::p3_weyl_hook_response::{
        CUBIC_PLAN_PAIRS, CubicPlanEntry, CubicSketchPlan, primal_bracket,
    };
    let p = u64::from(data.prime);
    let signed = |x: u32| {
        let r = (u64::from(x) * u64::from(QUARTIC_INTEGER_DENOMINATOR)) % p;
        let n = if r <= p / 2 {
            r as i64
        } else {
            r as i64 - p as i64
        };
        i16::try_from(n).map_err(|_| "quartic integer numerator exceeds i16")
    };
    let table = build_quartic_plan(data, &primal_bracket()?);
    let mut offsets = Vec::new();
    let mut entries = Vec::new();
    for slice in table {
        let mut pairs = vec![Vec::new(); CUBIC_PLAN_PAIRS];
        for (key, value) in slice {
            if key.sector != 1 || key.output_coordinate != 0 || key.remove_mask.count_ones() != 2 {
                return Err("quartic plan must use the highest X5 coordinate".into());
            }
            let a = key.remove_mask.trailing_zeros();
            let b = 31 - key.remove_mask.leading_zeros();
            let e = CubicPlanEntry {
                real: signed(value.real)?,
                imaginary: signed(value.imaginary)?,
                coordinate: 0,
                axis: key.added_axes[0] + 11 * key.added_axes[1],
                sector: 1,
            };
            pairs[(a * 32 + b) as usize].push(e);
        }
        for mut b in pairs {
            offsets.push(u32::try_from(entries.len()).map_err(|_| "quartic plan exceeds u32")?);
            // Keep the same canonical integer ordering across primes.
            b.sort_by_key(|e| e.axis);
            entries.extend(b);
        }
    }
    offsets.push(u32::try_from(entries.len()).map_err(|_| "quartic plan exceeds u32")?);
    Ok(CubicSketchPlan { offsets, entries })
}

/// Rank a symmetric quartic without an auxiliary route label.
pub(crate) fn quartic_ordinal(mut axes: [u8; 4]) -> Option<usize> {
    axes.sort_unstable();
    if axes[3] >= 11 {
        return None;
    }
    // Weakly increasing a,b,c,d in [0,10] become four strictly
    // increasing coordinates in [0,13], then use the lex rank.
    let choose = |n: usize, k: usize| {
        if n < k {
            0
        } else {
            (0..k).fold(1, |r, j| r * (n - j) / (j + 1))
        }
    };
    let mut lo = 0;
    let mut out = 0;
    for (i, x) in axes.into_iter().enumerate() {
        let x = usize::from(x) + i;
        for j in lo..x {
            out += choose(13 - j, 3 - i);
        }
        lo = x + 1;
    }
    Some(out)
}

fn add<K: Ord>(rows: &mut BTreeMap<K, GaussianResidue>, key: K, x: GaussianResidue, p: u32) {
    let sum = rows.get(&key).copied().unwrap_or_default().add(x, p);
    if sum.is_zero() {
        rows.remove(&key);
    } else {
        rows.insert(key, sum);
    }
}

fn validate(source: &RecoupledSourceTerm) -> Result<(), String> {
    let [a, b] = source.momentum_pair;
    if a > b
        || b >= 11
        || source.free_spinor >= 32
        || source.exterior_mask.count_ones() != 12
        || source.coefficient == 0
    {
        return Err("invalid quartic hook source".into());
    }
    Ok(())
}

// Each event removes a for the inner g, then b for the outer f.
// There is no independent contraction on the intermediate gauge derivative:
// that cross-bracket has exactly one momentum and belongs to the cubic.
fn double_events(mask: u32, mut emit: impl FnMut(u32, u8, u8, i8)) {
    let mut aa = mask;
    while aa != 0 {
        let a = aa.trailing_zeros() as u8;
        aa &= aa - 1;
        let after = mask ^ (1 << a);
        let sa = right_contraction_sign(mask, usize::from(a)).unwrap() as i8;
        let mut bb = after;
        while bb != 0 {
            let b = bb.trailing_zeros() as u8;
            bb &= bb - 1;
            let sb = right_contraction_sign(after, usize::from(b)).unwrap() as i8;
            emit(after ^ (1 << b), a, b, -sa * sb);
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct QuarticPlanKey {
    pub remove_mask: u32,
    pub added_axes: [u8; 2],
    pub sector: u8,
    pub output_coordinate: u16,
}

pub(crate) type QuarticPlan = Vec<Vec<(QuarticPlanKey, GaussianResidue)>>;

fn half_bracket(table: &BracketTable, p: u32) -> Vec<Vec<Vec<(u8, GaussianResidue)>>> {
    let half = p.div_ceil(2);
    table
        .iter()
        .map(|r| {
            r.iter()
                .map(|axes| {
                    axes.iter()
                        .enumerate()
                        .filter_map(|(a, &(r, i))| {
                            let v = GaussianResidue {
                                real: i128_mod(r.into(), p),
                                imaginary: i128_mod(i.into(), p),
                            }
                            .scale(half, p);
                            (!v.is_zero()).then_some((a as u8, v))
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

fn readout(data: &ModularFxStaticData) -> BTreeMap<(u8, u8, u16), GaussianResidue> {
    let p = data.prime;
    let mut out = BTreeMap::new();
    for t in &data.target {
        let slot = usize::from(t.vector_weight) * 32 + usize::from(t.spinor_weight);
        for v in &data.templates
            [data.template_offsets[slot] as usize..data.template_offsets[slot + 1] as usize]
        {
            add(
                &mut out,
                (v.derivative_spinor, v.sector, v.output_coordinate),
                v.coefficient.scale(t.coefficient, p),
                p,
            );
        }
    }
    out
}

/// Pre-merge both removal orientations and the two momentum factors. Each
/// slice uses the sign for removing the lower spinor index first. The exact
/// field representation is separate from a future cross-prime integer ABI.
pub(crate) fn build_quartic_plan(
    data: &ModularFxStaticData,
    bracket: &BracketTable,
) -> QuarticPlan {
    let p = data.prime;
    let readout = readout(data);
    let brackets = half_bracket(bracket, p);
    data.gauge_by_degree_and_free_spinor
        .iter()
        .map(|gauges| {
            let mut rows = BTreeMap::new();
            for g in gauges {
                for (&(f, sector, output_coordinate), &z) in &readout {
                    let common = z.multiply(g.coefficient, p);
                    for a in 0..32 {
                        for b in 0..32 {
                            if a == b {
                                continue;
                            }
                            for &(r, x) in &brackets[a][usize::from(g.derivative_spinor)] {
                                for &(s, y) in &brackets[b][usize::from(f)] {
                                    let v = common.multiply(x, p).multiply(y, p);
                                    add(
                                        &mut rows,
                                        QuarticPlanKey {
                                            remove_mask: (1 << a) | (1 << b),
                                            added_axes: [r.min(s), r.max(s)],
                                            sector,
                                            output_coordinate,
                                        },
                                        if a < b { v.negate(p) } else { v },
                                        p,
                                    );
                                }
                            }
                        }
                    }
                }
            }
            rows.into_iter().collect()
        })
        .collect()
}

pub(crate) fn apply_quartic_plan(
    terms: &[RecoupledSourceTerm],
    plan: &QuarticPlan,
    p: u32,
) -> Result<BTreeMap<QuarticHookRow, GaussianResidue>, String> {
    let mut result = BTreeMap::new();
    if plan.len() != GAUGE_DEGREE_COUNT * 32 {
        return Err("wrong quartic plan shape".into());
    }
    for t in terms {
        validate(t)?;
        for d in 0..GAUGE_DEGREE_COUNT {
            for (key, value) in &plan[d * 32 + usize::from(t.free_spinor)] {
                let m = t.exterior_mask;
                if m & key.remove_mask != key.remove_mask {
                    continue;
                }
                let a = key.remove_mask.trailing_zeros() as usize;
                let b = (31 - key.remove_mask.leading_zeros()) as usize;
                let s = right_contraction_sign(m, a).unwrap()
                    * right_contraction_sign(m ^ (1 << a), b).unwrap();
                let mut momentum = [
                    t.momentum_pair[0],
                    t.momentum_pair[1],
                    key.added_axes[0],
                    key.added_axes[1],
                ];
                momentum.sort_unstable();
                let x = value.scale(i128_mod(t.coefficient, p), p);
                add(
                    &mut result,
                    QuarticHookRow {
                        gauge_degree: d as u8,
                        momentum,
                        sector: key.sector,
                        output_coordinate: key.output_coordinate,
                        exterior_mask: m ^ key.remove_mask,
                    },
                    if s < 0 { x.negate(p) } else { x },
                    p,
                );
            }
        }
    }
    Ok(result)
}

/// Literal event oracle, retaining route identity until the final monomial sum.
pub(crate) fn accumulate_quartic_direct(
    terms: &[RecoupledSourceTerm],
    data: &ModularFxStaticData,
    bracket: &BracketTable,
) -> Result<BTreeMap<QuarticHookRow, GaussianResidue>, String> {
    let p = data.prime;
    let brackets = half_bracket(bracket, p);
    let outer = readout(data);
    let mut out = BTreeMap::new();
    for t in terms {
        validate(t)?;
        for d in 0..GAUGE_DEGREE_COUNT {
            for g in &data.gauge_by_degree_and_free_spinor[d * 32 + usize::from(t.free_spinor)] {
                for (&(f, sector, output_coordinate), &h) in &outer {
                    let common = h
                        .multiply(g.coefficient, p)
                        .scale(i128_mod(t.coefficient, p), p);
                    double_events(t.exterior_mask, |mask, a, b, sign| {
                        for &(r, x) in &brackets[usize::from(a)][usize::from(g.derivative_spinor)] {
                            for &(s, y) in &brackets[usize::from(b)][usize::from(f)] {
                                let mut momentum = [t.momentum_pair[0], t.momentum_pair[1], r, s];
                                momentum.sort_unstable();
                                let v = common.multiply(x, p).multiply(y, p);
                                add(
                                    &mut out,
                                    QuarticHookRow {
                                        gauge_degree: d as u8,
                                        momentum,
                                        sector,
                                        output_coordinate,
                                        exterior_mask: mask,
                                    },
                                    if sign < 0 { v.negate(p) } else { v },
                                    p,
                                );
                            }
                        }
                    });
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eleven_dimensional_second_momentum_gpu::{
        FxTemplateEntry, GPU_FX_PRIMES, TargetEntry, dephase_source_gauge_operators,
        modular_gauge_entries_from_basis,
        p3_weyl_hook_response::{balanced_events, primal_bracket},
        right_wedge_sign,
    };
    use num_rational::Ratio;
    use sha2::{Digest, Sha256};

    type Ordered = BTreeMap<(Vec<u8>, u32), Ratio<i64>>;
    fn bracket(a: u8, b: u8) -> (u8, i64) {
        let (r, s) = (a.min(b), a.max(b));
        ((r + 2 * s) % 3, i64::from((r + 1) * (s + 2)) - 4)
    }
    fn ordered(word: Vec<u8>, mut momenta: Vec<u8>, z: Ratio<i64>, out: &mut Ordered) {
        if z == Ratio::from_integer(0) {
            return;
        }
        for j in 0..word.len().saturating_sub(1) {
            let (a, b) = (word[j], word[j + 1]);
            if a < b {
                continue;
            }
            let (axis, coefficient) = bracket(a, b);
            let mut shorter = word.clone();
            shorter.drain(j..j + 2);
            let mut shifted = momenta.clone();
            shifted.push(axis);
            ordered(
                shorter,
                shifted,
                z * coefficient * if a == b { 1 } else { 2 },
                out,
            );
            if a != b {
                let mut swapped = word;
                swapped.swap(j, j + 1);
                ordered(swapped, momenta, -z, out);
            }
            return;
        }
        momenta.sort_unstable();
        let key = (momenta, word.into_iter().fold(0, |m, i| m | (1 << i)));
        let x = out.entry(key.clone()).or_default();
        *x += z;
        if *x == Ratio::from_integer(0) {
            out.remove(&key);
        }
    }
    fn antisym(rest: &[u8], word: &mut Vec<u8>, sign: i64, sink: &mut impl FnMut(&[u8], i64)) {
        if rest.is_empty() {
            sink(word, sign);
            return;
        }
        for i in 0..rest.len() {
            let mut tail = rest.to_vec();
            word.push(tail.remove(i));
            antisym(&tail, word, if i % 2 == 0 { sign } else { -sign }, sink);
            word.pop();
        }
    }
    fn slots(mask: u32) -> Vec<u8> {
        (0..32).filter(|j| mask & (1 << j) != 0).collect()
    }
    fn factorial(n: usize) -> i64 {
        (1..=n as i64).product()
    }
    fn emit_weyl(mask: u32, momentum: Vec<u8>, n: i64, out: &mut Ordered) {
        let labels = slots(mask);
        antisym(&labels, &mut Vec::new(), 1, &mut |word, s| {
            ordered(
                word.to_vec(),
                momentum.clone(),
                Ratio::new(n * s, factorial(labels.len())),
                out,
            )
        });
    }

    fn highest_x5(
        p: u32,
        gauge: &[(
            usize,
            Vec<usize>,
            crate::eleven_dimensional_clifford::Matrix,
        )],
    ) -> ModularFxStaticData {
        let mut data = ModularFxStaticData {
            prime: p,
            gauge_by_degree_and_free_spinor: modular_gauge_entries_from_basis(p, gauge).unwrap(),
            target: vec![TargetEntry {
                vector_weight: 0,
                spinor_weight: 0,
                coefficient: 1,
            }],
            template_offsets: vec![1; 11 * 32 + 1],
            templates: vec![FxTemplateEntry {
                derivative_spinor: 0,
                sector: 1,
                output_coordinate: 0,
                coefficient: GaussianResidue {
                    real: 1,
                    imaginary: 0,
                },
            }],
            semantic_sha256: String::new(),
        };
        data.template_offsets[0] = 0;
        data
    }

    // Independent CPU replay: collect the full Weyl coefficient keys,
    // multiply by the central momentum, then project the summed rows.
    // This does not use the CUDA integer plans or device ordinal formula.
    fn dressed_column_zero(
        terms: &[RecoupledSourceTerm],
        source_digest: &str,
        pbw_digest: &str,
        ordinal: usize,
        end: usize,
        lowest: bool,
        output: std::ffi::OsString,
    ) {
        use crate::eleven_dimensional_second_momentum_gpu::{
            FUNCTIONAL_ROW_COUNT,
            p3_weyl_hook_response::{CUBIC_HOOK_SKETCH_ROWS, accumulate_primal_cubic_hook},
            physical_x5_transverse_source_factors,
        };
        fn mix(x: u64) -> u64 {
            let x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            let x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
            x ^ (x >> 31)
        }
        fn push(
            m: &mut BTreeMap<(Vec<u8>, u32), GaussianResidue>,
            slot: u8,
            momentum: &[u8],
            mask: u32,
            value: GaussianResidue,
            p: u32,
            lowest: bool,
        ) {
            assert!(slot < 2);
            let mut powers = momentum.to_vec();
            powers.push((if slot == 0 { 2 } else { 0 }) + u8::from(lowest));
            powers.sort_unstable();
            add(m, (powers, mask), value, p);
        }
        fn monomials(rest: usize, low: u8, path: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
            if rest == 0 {
                out.push(path.clone());
                return;
            }
            for i in low..11 {
                path.push(i);
                monomials(rest - 1, i, path, out);
                path.pop();
            }
        }
        let gauge = physical_x5_transverse_source_factors(lowest);
        let bracket = primal_bracket().unwrap();
        let mut summaries = Vec::new();
        for p in GPU_FX_PRIMES {
            let data = highest_x5(p, &gauge);
            let mut maps: [BTreeMap<(Vec<u8>, u32), GaussianResidue>; 3] = Default::default();
            for t in terms {
                let v = i128_mod(t.coefficient, p);
                for slot in 0..2 {
                    for g in &data.gauge_by_degree_and_free_spinor
                        [slot * 32 + usize::from(t.free_spinor)]
                    {
                        let b = usize::from(g.derivative_spinor);
                        let Some(s0) = right_wedge_sign(t.exterior_mask, b) else {
                            continue;
                        };
                        let ring = t.exterior_mask | (1 << b);
                        let Some(s1) = right_wedge_sign(ring, 0) else {
                            continue;
                        };
                        let z = g.coefficient.scale(v, p);
                        push(
                            &mut maps[0],
                            slot as u8,
                            &t.momentum_pair,
                            ring | 1,
                            if s0 == s1 { z } else { z.negate(p) },
                            p,
                            lowest,
                        );
                    }
                }
            }
            for (k, z) in accumulate_primal_cubic_hook(&data, terms).unwrap() {
                assert_eq!((k.sector, k.output_coordinate), (1, 0));
                push(
                    &mut maps[1],
                    k.gauge_degree,
                    &k.momentum,
                    k.exterior_mask,
                    z,
                    p,
                    lowest,
                );
            }
            for (k, z) in accumulate_quartic_direct(terms, &data, &bracket).unwrap() {
                assert_eq!((k.sector, k.output_coordinate), (1, 0));
                push(
                    &mut maps[2],
                    k.gauge_degree,
                    &k.momentum,
                    k.exterior_mask,
                    z,
                    p,
                    lowest,
                );
            }
            let mut row_stats = Vec::new();
            for (band, map) in maps.into_iter().enumerate() {
                let mut basis = Vec::new();
                monomials(band + 3, 0, &mut Vec::new(), &mut basis);
                assert_eq!(basis.len(), [286, 1001, 3003][band]);
                let mut rows = vec![
                    GaussianResidue::zero();
                    [
                        FUNCTIONAL_ROW_COUNT,
                        CUBIC_HOOK_SKETCH_ROWS,
                        QUARTIC_HOOK_SKETCH_ROWS
                    ][band]
                ];
                for ((monomial, mask), &z) in &map {
                    let m = basis.binary_search(monomial).unwrap() as u64;
                    let (hash, row) = match band {
                        0 => {
                            let cut = mask ^ (1 << (31 - mask.leading_zeros()));
                            let base = u64::from(cut).rotate_left(43)
                                ^ (1 << 9)
                                ^ 0x02d1_3000_0000_0001
                                ^ 0x1000_2000_0000_0005;
                            (
                                mix(base ^ ((2 * m + 1) << 45) ^ 0xe48f_3bc0_6931_45c5),
                                64 * m + 32,
                            )
                        }
                        1 => (
                            mix(u64::from(*mask)
                                ^ 0x5e20_0f10_13aa_0000
                                ^ ((2 * m + 1) << 45)
                                ^ 0xe48f_3bc0_6931_45c5),
                            64 * m + 32,
                        ),
                        _ => (
                            mix(u64::from(*mask) ^ 0x9a2d_34c7_0041_d15b ^ (m << 32)),
                            32 * m,
                        ),
                    };
                    let j = (row + (hash & 31)) as usize;
                    rows[j] = rows[j].add(if hash >> 63 == 0 { z } else { z.negate(p) }, p);
                }
                let mut hash = Sha256::new();
                for z in &rows {
                    hash.update(z.real.to_le_bytes());
                    hash.update(z.imaginary.to_le_bytes());
                }
                row_stats.push(serde_json::json!({
                    "band":(["leading","cubic","quartic"][band]),
                    "canonical_uncompressed_nonzero":map.len(),
                    "allocated_rows":rows.len(),
                    "residue_sha256":format!("{:x}",hash.finalize()),
                    "sketched_nonzero":rows.iter().filter(|z|!z.is_zero()).count(),
                }));
            }
            summaries.push(serde_json::json!({"prime":p,"bands":row_stats}));
        }
        std::fs::write(
            output,
            serde_json::to_vec_pretty(&serde_json::json!({
                "schema":"11d-physical-x5-transverse-exact-column-zero-v1",
                "raw_source_transcript":source_digest,
                "source_pbw_plan_sha256":pbw_digest,
                "raw_source_terms":terms.len(),
                "global_column_ordinal":ordinal,
                "word_end_exclusive":end,
            "source_gauge_profile":if lowest {"lowest-transverse-Koszul"} else {"highest-transverse-Koszul"},
                "fields":summaries,
            }))
            .unwrap(),
        )
        .unwrap();
    }

    fn lowest_scalar_column_replay(
        terms: &[RecoupledSourceTerm], source_digest: &str, pbw_digest: &str,
        ordinal: usize, end: usize, output: std::ffi::OsString,
    ) {
        use crate::eleven_dimensional_second_momentum_gpu::{
            GpuFxColumnInput, accumulate_column_cpu, physical_x5_form_gauge_seeds,
            p3_weyl_hook_response::{CUBIC_HOOK_SKETCH_ROWS, accumulate_primal_cubic_hook, cubic_hook_sketch_assignment},
        };
        let gauge=physical_x5_form_gauge_seeds(true).into_iter().enumerate().map(|(d,mut m)| {
            if d!=2 && d!=5 {for c in m.iter_mut().flatten() { *c=Default::default(); }}
            (d,vec![],m)
        }).collect::<Vec<_>>();
        let bracket=primal_bracket().unwrap();
        let column=GpuFxColumnInput {global_ordinal:ordinal,source_label:String::new(),
            source_copy:0,terms:terms.to_vec(),raising_residuals:[0;5]};
        let mut all=Vec::new();
        for p in GPU_FX_PRIMES {
            let data=highest_x5(p,&gauge);
            let l=accumulate_column_cpu(&data,&column).unwrap().rows;
            let mut c=vec![GaussianResidue::zero();CUBIC_HOOK_SKETCH_ROWS];
            let mut q=vec![GaussianResidue::zero();QUARTIC_HOOK_SKETCH_ROWS];
            for (row,z) in accumulate_primal_cubic_hook(&data,terms).unwrap() {
                let (j,sign)=cubic_hook_sketch_assignment(row).unwrap();
                c[j]=c[j].add(if sign<0 {z.negate(p)} else {z},p);
            }
            for (row,z) in accumulate_quartic_direct(terms,&data,&bracket).unwrap() {
                let (j,sign)=quartic_hook_sketch_assignment(row).unwrap();
                q[j]=q[j].add(if sign<0 {z.negate(p)} else {z},p);
            }
            let mut bands=Vec::new();
            for (band,rows) in [("leading",l),("cubic",c),("quartic",q)] {
                let mut hash=Sha256::new();
                for z in &rows {
                    hash.update(z.real.to_le_bytes());
                    hash.update(z.imaginary.to_le_bytes());
                }
                bands.push(serde_json::json!({"band":band,"residue_sha256":format!("{:x}",hash.finalize()),
                    "sketched_nonzero":rows.iter().filter(|z|!z.is_zero()).count()}));
            }
            all.push(serde_json::json!({"prime":p,"bands":bands}));
        }
        std::fs::write(output,serde_json::to_vec_pretty(&serde_json::json!({
            "schema":"11d-physical-x5-lowest-scalar-free-column-v1",
            "source_gauge_profile":"lowest-scalar-forms",
            "raw_source_transcript":source_digest,
            "source_pbw_plan_sha256":pbw_digest,"raw_source_terms":terms.len(),
            "global_column_ordinal":ordinal,"word_end_exclusive":end,"fields":all,
        })).unwrap()).unwrap();
    }

    #[test]
    fn all_three_weyl_bands_match_uncollected_ordered_words() {
        let mut tested = 0;
        let mut nonzero_quartic = 0;
        for mask in (0..16_u32).filter(|m| m.count_ones() % 2 == 0) {
            let labels = slots(mask);
            for f in 0..5 {
                for g in 0..5 {
                    let mut left = Ordered::new();
                    antisym(&labels, &mut vec![f], 1, &mut |w, sg| {
                        let mut w = w.to_vec();
                        w.push(g);
                        ordered(
                            w,
                            vec![],
                            Ratio::new(-sg, factorial(labels.len())),
                            &mut left,
                        )
                    });
                    let mut right = Ordered::new();
                    if let Some(sg) = right_wedge_sign(mask, usize::from(g)) {
                        let next = mask | (1 << g);
                        if let Some(sf) = right_wedge_sign(next, usize::from(f)) {
                            emit_weyl(next | (1 << f), vec![], i64::from(sg * sf), &mut right);
                        }
                    }
                    balanced_events(mask, g, f, &mut |k, a, b, sign| {
                        let (axis, v) = bracket(a, b);
                        emit_weyl(k, vec![axis], i64::from(sign) * v, &mut right);
                    });
                    double_events(mask, |k, a, b, sign| {
                        let (r, x) = bracket(a, g);
                        let (s, y) = bracket(b, f);
                        let v = i64::from(sign) * x * y;
                        nonzero_quartic += usize::from(v != 0);
                        emit_weyl(k, vec![r, s], v, &mut right);
                    });
                    assert_eq!(left, right, "mask {mask:b}, outer {f}, inner {g}");
                    tested += 1;
                }
            }
        }
        assert_eq!(tested, 200);
        assert!(nonzero_quartic > 100);
    }

    #[test]
    fn quartic_compact_plan_matches_actual_primal_bracket_and_source_gauge_tables() {
        let mut gauge = crate::eleven_dimensional_clifford::gauge_form_operator_basis();
        dephase_source_gauge_operators(&mut gauge);
        let bracket = primal_bracket().unwrap();
        fn gcd(mut x: i64, mut y: i64) -> i64 {
            while y != 0 {
                (x, y) = (y, x % y);
            }
            x
        }
        let mut gauge_den = 1_i64;
        for d in 0..GAUGE_DEGREE_COUNT {
            let m = &gauge.iter().find(|(deg, _, _)| *deg == d).unwrap().2;
            for z in m.iter().flatten() {
                for den in [*z.re.denom(), *z.im.denom()] {
                    gauge_den = gauge_den / gcd(gauge_den, den) * den;
                }
            }
        }
        // Two Weyl half-brackets. The actual post-hook row is unit here,
        // so the stream's 1/8 plan/input-rescale pair has already canceled.
        let common_den = gauge_den * 4;
        let mut coefficients = Vec::new();
        let mut seed = 0xb921_f01d_8aa3_9875_u64;
        let mut terms = Vec::new();
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for j in 0..512 {
            let mut mask = 0_u32;
            while mask.count_ones() < 12 {
                mask |= 1 << (next() % 32);
            }
            let mut pair = [(next() % 11) as u8, (next() % 11) as u8];
            pair.sort_unstable();
            terms.push(RecoupledSourceTerm {
                momentum_pair: pair,
                free_spinor: (j % 32) as u8,
                exterior_mask: mask,
                coefficient: i128::from(next() % 971) + 1,
            });
        }
        let mut stats = Vec::new();
        for p in GPU_FX_PRIMES {
            let data = highest_x5(p, &gauge);
            let plan = build_quartic_plan(&data, &bracket);
            let reference = accumulate_quartic_direct(&terms, &data, &bracket).unwrap();
            assert_eq!(apply_quartic_plan(&terms, &plan, p).unwrap(), reference);
            assert!(reference.keys().any(|r| r.gauge_degree == 1));
            let mut ordinals = Vec::new();
            for a in 0..11 {
                for b in a..11 {
                    for c in b..11 {
                        for d in c..11 {
                            ordinals.push(quartic_ordinal([d, b, a, c]).unwrap());
                        }
                    }
                }
            }
            assert_eq!(ordinals, (0..QUARTIC_MONOMIAL_COUNT).collect::<Vec<_>>());
            let signed = |x: u32| {
                let y = i64::from(x) * common_den % i64::from(p);
                let z = if y > i64::from(p / 2) {
                    y - i64::from(p)
                } else {
                    y
                };
                i16::try_from(z).expect("quartic plan numerator exceeds i16")
            };
            let plan_entries = plan.iter().map(Vec::len).sum::<usize>();
            let lift = plan
                .iter()
                .map(|v| {
                    v.iter()
                        .map(|(k, z)| (*k, signed(z.real), signed(z.imaginary)))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let mut hash = Sha256::new();
            for (k, v) in &reference {
                hash.update([k.gauge_degree, k.sector]);
                hash.update(k.momentum);
                hash.update(k.output_coordinate.to_le_bytes());
                hash.update(k.exterior_mask.to_le_bytes());
                hash.update(v.real.to_le_bytes());
                hash.update(v.imaginary.to_le_bytes());
            }
            stats.push(serde_json::json!({"prime":p,"plan_entries":plan_entries,
                "nonzero_canonical_rows":reference.len(),
                "one_form_nonzero_rows":reference.keys().filter(|k|k.gauge_degree==1).count(),
                "row_sha256":format!("{:x}",hash.finalize())}));
            coefficients.push(lift);
        }
        assert!(coefficients.windows(2).all(|v| v[0] == v[1]));
        if let Some(out) = std::env::var_os("ADYNKRA_FK_QUARTIC_X5_RECEIPT") {
            std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
                "schema":"11d-post-hook-x5-quartic-exact-plan-canary-v1",
                "canonical_quartic_momenta":QUARTIC_MONOMIAL_COUNT,
                "leading_cubic_quartic_ordered_word_controls":200,
                "actual_primal_bracket_and_source_gauge_table":true,
                "synthetic_degree12_source_terms":terms.len(),
                "common_coefficient_denominator":common_den,
                "identical_integer_lift_all_three_primes":true,
                "fields":stats,
                "scope":"Exact low-volume oracle and compact host plan; not a production GPU quartic run."
            })).unwrap()).unwrap();
        }
    }

    #[test]
    fn quartic_replay_actual_column_zero_matches_the_sealed_lowering_transcript() {
        use crate::eleven_dimensional_level16_couplings::CanonicalSparseHighest64;
        use crate::eleven_dimensional_second_momentum_full_fx::{
            FullFxColumnEvent, gpu_column_preflight,
            visit_gpu_column_contribution_events_range_from_handles,
        };
        use std::path::Path;
        let map_root = Path::new("results/adynkra_11d_second_momentum_full_maps");
        let dressed = std::env::var_os("ADYNKRA_FK_TRANSVERSE_X5_COLUMN_ZERO");
        let ordinal = if dressed.is_some() {
            std::env::var("ADYNKRA_FK_TRANSVERSE_X5_PILOT_ORDINAL").map_or(0,|s| s.parse().unwrap())
        } else {0};
        let pre = gpu_column_preflight(ordinal, map_root).unwrap();
        let end = if dressed.is_some() {
            std::env::var("ADYNKRA_FK_TRANSVERSE_X5_PILOT_END").map_or(pre.pbw_word_count,|s| s.parse().unwrap())
        } else {pre.pbw_word_count};
        assert!(end>0 && end<=pre.pbw_word_count);
        let mut terms = Vec::new();
        let mut hash = Sha256::new();
        hash.update(super::super::GPU_FX_SCHEMA.as_bytes());
        hash.update(b"\0streamed-source-terms-v1\0");
        let info = visit_gpu_column_contribution_events_range_from_handles(
            &pre,
            map_root,
            0,
            end,
            |h| h.lower_for_cpu_reference(&[], &mut 0),
            |h: &CanonicalSparseHighest64, word, max| h.lower_for_cpu_reference(word, max),
            |h, sink| {
                h.visit_terms(sink)?;
                Ok(h.term_count() as u64)
            },
            |event| {
                if let FullFxColumnEvent::Term { term, .. } = event {
                    hash.update(term.momentum_pair);
                    hash.update([term.free_spinor]);
                    hash.update(term.exterior_mask.to_le_bytes());
                    hash.update(term.coefficient.to_le_bytes());
                    terms.push(term);
                }
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(info.global_ordinal, ordinal);
        let mut outer = Sha256::new();
        outer.update(super::super::GPU_FX_SCHEMA.as_bytes());
        outer.update(b"\0bounded-streamed-source-v1\0");
        outer.update((ordinal as u64).to_le_bytes());
        outer.update(pre.source_dynkin_label.as_bytes());
        outer.update((pre.source_copy as u64).to_le_bytes());
        outer.update((terms.len() as u64).to_le_bytes());
        outer.update(hash.finalize());
        let digest = format!("{:x}", outer.finalize());
        if ordinal==0 && end==6 {
            assert_eq!(terms.len(), 48048);
            assert_eq!(digest,"8830c206732b508c7f9ac6342a8f39e2fffc50c022151c32b8dfa4e1d151d00b");
        }
        if let Some(out)=std::env::var_os("ADYNKRA_FK_ORDINARY_WEYL_NULL_A_COLUMN") {
            super::super::p3_x2_source_transport::actual_ordinary_weyl_null_slice(&terms,&digest,out);
            return;
        }
        if let Some(out)=std::env::var_os("ADYNKRA_FK_X5_SCALAR_DIVISION_RECEIPT") {
            super::super::p3_x5_scalar_division::actual_column(&terms,&digest,ordinal,end,out);
            return;
        }
        if let Some(out)=std::env::var_os("ADYNKRA_FK_X5_POLARITY_RECEIPT") {
            use crate::eleven_dimensional_second_momentum_gpu::{
                p3_x2_source_transport::actual_x5_polarity, physical_x5_form_gauge_seeds,
            };
            let orientation=actual_x5_polarity(&terms);
            let high=physical_x5_form_gauge_seeds(false);
            assert_eq!(high[5].iter().flatten().filter(|&z| *z!=Default::default()).count(),1);
            assert_ne!(high[5][31][0],Default::default());
            let mut cart=crate::eleven_dimensional_clifford::gauge_form_operator_basis();
            dephase_source_gauge_operators(&mut cart);
            let mut checks=Vec::new();
            for p in GPU_FX_PRIMES {
                let data=highest_x5(p,&cart);
                let mut rows=BTreeMap::new();
                for t in &terms {
                    for g in &data.gauge_by_degree_and_free_spinor[5*32+usize::from(t.free_spinor)] {
                        let b=usize::from(g.derivative_spinor);
                        let Some(s0)=right_wedge_sign(t.exterior_mask,b) else {continue;};
                        let w=t.exterior_mask|(1<<b);
                        let Some(s1)=right_wedge_sign(w,0) else {continue;};
                        let z=g.coefficient.scale(i128_mod(t.coefficient,p),p);
                        add(&mut rows,(t.momentum_pair,w|1),if s0==s1 {z} else {z.negate(p)},p);
                    }
                }
                assert!(!rows.is_empty());
                checks.push(serde_json::json!({"prime":p,"cartesian_G5_leading_nonzero_exact_rows":rows.len()}));
            }
            std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
                "schema":"11d-physical-x5-actual-row-dual-polarity-v1",
                "source_sha256":digest,
                "row_orientation":orientation,
                "highest_G5_has_derivative_zero":true,
                "highest_G5_leading_zero_by_exterior_square":true,
                "cartesian_G5_counterexample":checks,
                "conclusion":"The positive-root stabilizer of the actual row needs lowest source parameter seeds."
            })).unwrap()).unwrap();
            return;
        }
        if let Some(path)=dressed {
            match std::env::var("ADYNKRA_FK_X5_CPU_PROFILE").as_deref() {
                Ok("lowest-scalar")=>lowest_scalar_column_replay(&terms,&digest,&pre.pbw_plan_sha256,ordinal,end,path),
                Ok("lowest-transverse")=>dressed_column_zero(&terms,&digest,&pre.pbw_plan_sha256,ordinal,end,true,path),
                _=>dressed_column_zero(&terms,&digest,&pre.pbw_plan_sha256,ordinal,end,false,path),
            }
            return;
        }
        assert_eq!((ordinal,end),(0,6));
        let mut gauge = crate::eleven_dimensional_clifford::gauge_form_operator_basis();
        dephase_source_gauge_operators(&mut gauge);
        let bracket = primal_bracket().unwrap();
        let mut by_prime = Vec::new();
        for p in GPU_FX_PRIMES {
            let data = highest_x5(p, &gauge);
            let plan = build_quartic_plan(&data, &bracket);
            let expected = accumulate_quartic_direct(&terms, &data, &bracket).unwrap();
            assert_eq!(apply_quartic_plan(&terms, &plan, p).unwrap(), expected);
            let mut hash = Sha256::new();
            let mut by_degree = [0; 6];
            let mut sketch = vec![GaussianResidue::zero(); QUARTIC_HOOK_SKETCH_ROWS];
            for (k, z) in expected {
                by_degree[usize::from(k.gauge_degree)] += 1;
                hash.update([k.gauge_degree, k.sector]);
                hash.update(k.momentum);
                hash.update(k.output_coordinate.to_le_bytes());
                hash.update(k.exterior_mask.to_le_bytes());
                hash.update(z.real.to_le_bytes());
                hash.update(z.imaginary.to_le_bytes());
                let (j, sign) = quartic_hook_sketch_assignment(k).unwrap();
                sketch[j] = sketch[j].add(if sign < 0 { z.negate(p) } else { z }, p);
            }
            let mut sketch_hash = Sha256::new();
            for z in &sketch {
                sketch_hash.update(z.real.to_le_bytes());
                sketch_hash.update(z.imaginary.to_le_bytes());
            }
            by_prime.push(
                serde_json::json!({"prime":p,"nonzero_rows_by_source_gauge_degree":by_degree,
                "dense_sketch_rows":sketch.len(),"dense_sketch_sha256":format!("{:x}",sketch_hash.finalize()),
                "dense_sketch_nonzero":sketch.iter().filter(|z|!z.is_zero()).count(),
                "exact_canonical_row_sha256":format!("{:x}",hash.finalize())}),
            );
        }
        if let Some(out) = std::env::var_os("ADYNKRA_FK_QUARTIC_X5_COLUMN_ZERO") {
            std::fs::write(
                out,
                serde_json::to_vec_pretty(&serde_json::json!({
                    "schema":"11d-post-hook-x5-exact-quartic-column-zero-v1",
                    "raw_source_transcript":digest,"source_pbw_plan_sha256":pre.pbw_plan_sha256,
                    "raw_source_terms":terms.len(),"words":pre.pbw_word_count,"fields":by_prime,
                    "scope":"Full column zero only, actual highest X5 row; no joint rank inferred."
                }))
                .unwrap(),
            )
            .unwrap();
        }
    }

    #[test]
    fn actual_vector_seed_has_a_quartic_only_control() {
        let mut gauge = crate::eleven_dimensional_clifford::gauge_form_operator_basis();
        dephase_source_gauge_operators(&mut gauge);
        let bracket = primal_bracket().unwrap();
        let mut witness = None;
        let mut checks = Vec::new();
        for p in GPU_FX_PRIMES {
            let mut data = highest_x5(p, &gauge);
            for (i, g) in data.gauge_by_degree_and_free_spinor.iter_mut().enumerate() {
                if i / 32 != 1 {
                    g.clear();
                }
            }
            let plan = build_quartic_plan(&data, &bracket);
            let mut found = None;
            for free in 0..32 {
                let entries = &data.gauge_by_degree_and_free_spinor[32 + free];
                if entries.len() != 1 {
                    continue;
                }
                let g = entries[0].derivative_spinor;
                if g == 0 || bracket[0][usize::from(g)].iter().any(|z| *z != (0, 0)) {
                    continue;
                }
                let fg = 1 | (1_u32 << g);
                if let Some((key, _)) = plan[32 + free]
                    .iter()
                    .find(|(k, _)| k.remove_mask & fg == 0)
                {
                    let mut mask = key.remove_mask | fg;
                    for i in 0..32 {
                        if mask.count_ones() == 12 {
                            break;
                        }
                        mask |= 1 << i;
                    }
                    found = Some((free as u8, g, mask));
                    break;
                }
            }
            let (free, g, mask) = found.expect("need a genuine degree-one double-only control");
            assert_eq!(*witness.get_or_insert((free, g, mask)), (free, g, mask));
            assert!(right_wedge_sign(mask, usize::from(g)).is_none());
            let mut cubic = BTreeMap::new();
            balanced_events(mask, g, 0, &mut |out, a, b, sg| {
                for (axis, &(r, i)) in bracket[usize::from(a)][usize::from(b)].iter().enumerate() {
                    let v = GaussianResidue {
                        real: i128_mod(i128::from(r) * i128::from(sg), p),
                        imaginary: i128_mod(i128::from(i) * i128::from(sg), p),
                    };
                    add(&mut cubic, (out, axis), v, p);
                }
            });
            assert!(cubic.is_empty());
            let source = RecoupledSourceTerm {
                momentum_pair: [0, 1],
                free_spinor: free,
                exterior_mask: mask,
                coefficient: 1,
            };
            let actual = apply_quartic_plan(&[source.clone()], &plan, p).unwrap();
            assert_eq!(
                actual,
                accumulate_quartic_direct(&[source], &data, &bracket).unwrap()
            );
            let (row, z) = actual
                .first_key_value()
                .expect("double-only control must give a nonzero row");
            checks.push(
                serde_json::json!({"prime":p,"nonzero_quartic_rows":actual.len(),
                "first_quartic_momentum":row.momentum,"first_exterior_mask":row.exterior_mask,
                "first_residue":[z.real,z.imaginary]}),
            );
        }
        let (free, g, mask) = witness.unwrap();
        if let Some(out) = std::env::var_os("ADYNKRA_FK_QUARTIC_X5_DOUBLE_ONLY") {
            std::fs::write(out,serde_json::to_vec_pretty(&serde_json::json!({
                "schema":"11d-post-hook-x5-actual-G1-quartic-only-control-v1",
                "production_gauge_degree":1,"gauge_derivative":g,"outer_derivative":0,
                "source_momentum":[0,1],"source_free_spinor":free,"source_exterior_mask":mask,
                "leading_and_one_contraction_vanish":true,"fields":checks,
                "scope":"One synthetic source term with the literal G1 parameter and highest X5; not asserted to lie in the 77-column span."
            })).unwrap()).unwrap();
        }
    }
}
