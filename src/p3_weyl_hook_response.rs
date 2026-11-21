//! Complete one-contraction symbol for the bounded F_X A G hook response.
//!
//! The A column is an even exterior Weyl symbol. G multiplies on the right;
//! the derivative in F_X multiplies on the left. We use the overall minus
//! sign that makes the outer wedge agree with the archived right-wedge
//! convention on the odd intermediate. Each bracket is B = {D,D}/2.

use std::collections::BTreeMap;

use super::{
    GAUGE_DEGREE_COUNT, GPU_FX_FUNCTIONAL_SEEDS, GaussianResidue, ModularFxStaticData,
    RecoupledSourceTerm, i128_mod, right_wedge_sign,
};
use crate::eleven_dimensional_level16_couplings::right_contraction_sign;
use crate::eleven_dimensional_second_momentum_fx::SECOND_MOMENTUM_FX_BUCKETS_PER_SEED;

/// A physical cubic monomial has no distinguished contraction momentum.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct CubicHookRow {
    pub gauge_degree: u8,
    pub momentum: [u8; 3],
    pub sector: u8,
    pub output_coordinate: u16,
    pub exterior_mask: u32,
}

pub(crate) const CUBIC_MONOMIAL_COUNT: usize = 286;
pub(crate) const CUBIC_HOOK_SKETCH_ROWS: usize =
    GAUGE_DEGREE_COUNT * CUBIC_MONOMIAL_COUNT * 2 * SECOND_MOMENTUM_FX_BUCKETS_PER_SEED;

#[cfg(feature = "fk-primal-p3")]
pub(crate) const CUBIC_PLAN_DENOMINATOR: u32 = 26_880;
#[cfg(feature = "fk-primal-p3")]
pub(crate) const CUBIC_PLAN_PAIRS: usize = 1025;

#[cfg(feature = "fk-primal-p3")]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(C)]
pub(crate) struct CubicPlanEntry {
    pub real: i16,
    pub imaginary: i16,
    pub coordinate: u16,
    pub axis: u8,
    pub sector: u8,
}

#[cfg(feature = "fk-primal-p3")]
#[derive(Debug, Eq, PartialEq)]
pub(crate) struct CubicSketchPlan {
    pub offsets: Vec<u32>,
    pub entries: Vec<CubicPlanEntry>,
}

/// All 726 (source-pair, contraction-axis) routes map to 286 physical cubics.
/// The same ordinal is obtained for each permutation of the three momenta.
pub(crate) fn cubic_ordinal(mut triple: [u8; 3]) -> Option<usize> {
    triple.sort_unstable();
    let [a, b, c] = triple.map(usize::from);
    if c >= 11 {
        return None;
    }
    let n = 13 - a;
    Some(CUBIC_MONOMIAL_COUNT - n * (n - 1) * (n - 2) / 6 + (b - a) * (23 - a - b) / 2 + c - b)
}

fn mix64(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

/// A fixed integer linear projection on physical cubic-hook rows. In
/// particular, no branch, split momentum, prime, or column labels enter
/// the functional. A future GPU backend can reduce this projection directly.
pub(crate) fn cubic_hook_sketch_assignment(row: CubicHookRow) -> Result<(usize, i8), String> {
    let cubic = cubic_ordinal(row.momentum).ok_or("invalid hook momentum")?;
    if usize::from(row.gauge_degree) >= GAUGE_DEGREE_COUNT
        || row.sector >= 2
        || row.exterior_mask.count_ones() != 12
        || usize::from(row.output_coordinate)
            >= if row.sector == 0 {
                super::P3_X2_OUTPUT_COORDINATES
            } else {
                super::P3_X5_OUTPUT_COORDINATES
            }
    {
        return Err("invalid cubic hook row".into());
    }
    let sector_row = (usize::from(row.gauge_degree) * CUBIC_MONOMIAL_COUNT + cubic) * 2
        + usize::from(row.sector);
    let key = u64::from(row.exterior_mask)
        | (u64::from(row.output_coordinate) << 32)
        | ((sector_row as u64) << 45);
    let hash = mix64(key ^ GPU_FX_FUNCTIONAL_SEEDS[0] ^ 0x0332_0012_0000_0001);
    let bucket = (hash % SECOND_MOMENTUM_FX_BUCKETS_PER_SEED as u64) as usize;
    Ok((
        sector_row * SECOND_MOMENTUM_FX_BUCKETS_PER_SEED + bucket,
        if hash >> 63 == 0 { 1 } else { -1 },
    ))
}

fn contraction_then_wedge(
    mask: u32,
    partner: u8,
    wedge: u8,
    emit: &mut dyn FnMut(u32, u8, u8, i8),
) {
    let mut occupied = mask;
    while occupied != 0 {
        let r = occupied.trailing_zeros() as u8;
        occupied &= occupied - 1;
        let without_r = mask ^ (1 << r);
        if let Some(wedge_sign) = right_wedge_sign(without_r, usize::from(wedge)) {
            let contraction_sign = right_contraction_sign(mask, usize::from(r)).unwrap() as i8;
            emit(
                without_r | (1 << wedge),
                r,
                partner,
                contraction_sign * wedge_sign,
            );
        }
    }
}

/// w_f c_g - c_f w_g = w_f c_g + w_g c_f - B(f,g) I.
/// The first two terms can share the old replace-bit kernel shape. The last
/// term has to be represented explicitly; it also matters when f equals g.
pub(super) fn balanced_events(mask: u32, g: u8, f: u8, emit: &mut dyn FnMut(u32, u8, u8, i8)) {
    debug_assert_eq!(mask.count_ones() % 2, 0);
    contraction_then_wedge(mask, g, f, emit);
    contraction_then_wedge(mask, f, g, emit);
    emit(mask, f, g, -1);
}

pub(super) type BracketTable = Vec<Vec<[(i64, i64); 11]>>;

#[cfg(any(test,feature = "fk-primal-p3"))]
pub(super) fn primal_bracket() -> Result<BracketTable, String> {
    let table =
        crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    let mut output = vec![vec![[(0_i64, 0_i64); 11]; 32]; 32];
    for (axis, matrix) in table.iter().enumerate() {
        for (a, row) in matrix.iter().enumerate() {
            for (b, value) in row.iter().enumerate() {
                if *value.re.denom() != 1 || *value.im.denom() != 1 {
                    return Err("nonintegral primal translation bracket".into());
                }
                if *value != table[axis][b][a] {
                    return Err("asymmetric primal translation bracket".into());
                }
                output[a][b][axis] = (*value.re.numer(), *value.im.numer());
            }
        }
    }
    Ok(output)
}

/// Static native plan for the two replacement terms and the negative
/// unchanged-mask term. Full production must compare exact lifts across
/// all three pinned primes before uploading this common plan to CUDA.
#[cfg(feature = "fk-primal-p3")]
pub(crate) fn build_primal_cubic_sketch_plan(
    data: &ModularFxStaticData,
) -> Result<CubicSketchPlan, String> {
    let p = data.prime;
    let bracket = primal_bracket()?;
    let mut incoming = std::array::from_fn::<_, 32, _>(|_| Vec::new());
    for (r, candidates) in bracket.iter().enumerate() {
        for (partner, axes) in candidates.iter().enumerate() {
            for (axis, &(re, im)) in axes.iter().enumerate() {
                if re != 0 || im != 0 {
                    incoming[partner].push((
                        r,
                        axis,
                        GaussianResidue {
                            real: i128_mod(i128::from(re), p),
                            imaginary: i128_mod(i128::from(im), p),
                        },
                    ));
                }
            }
        }
    }
    let mut hooks = BTreeMap::<(usize, u8, u16), GaussianResidue>::new();
    for target in &data.target {
        let slot = usize::from(target.vector_weight) * 32 + usize::from(target.spinor_weight);
        for template in &data.templates
            [data.template_offsets[slot] as usize..data.template_offsets[slot + 1] as usize]
        {
            let value = hooks
                .entry((
                    usize::from(template.derivative_spinor),
                    template.sector,
                    template.output_coordinate,
                ))
                .or_default();
            *value = value.add(template.coefficient.scale(target.coefficient, p), p);
        }
    }
    hooks.retain(|_, value| !value.is_zero());
    let mut offsets = Vec::with_capacity(GAUGE_DEGREE_COUNT * 32 * CUBIC_PLAN_PAIRS + 1);
    let mut entries = Vec::new();
    let inverse_two = p.div_ceil(2);
    let lift = |value: u32| {
        let raw = u64::from(value) * u64::from(CUBIC_PLAN_DENOMINATOR) % u64::from(p);
        let signed = if raw <= u64::from(p / 2) {
            raw as i64
        } else {
            raw as i64 - i64::from(p)
        };
        i16::try_from(signed).map_err(|_| "cubic common plan coefficient exceeds i16")
    };
    for gauges in &data.gauge_by_degree_and_free_spinor {
        let mut slice = BTreeMap::<u32, GaussianResidue>::new();
        for gauge in gauges {
            let g = usize::from(gauge.derivative_spinor);
            let gauge_scale = gauge.coefficient.scale(inverse_two, p);
            for (&(f, sector, coordinate), &hook) in &hooks {
                let common = gauge_scale.multiply(hook, p);
                let mut add = |pair: usize, axis: usize, coefficient: GaussianResidue| {
                    let key = (pair as u32) << 18
                        | (axis as u32) << 14
                        | (u32::from(sector) << 13)
                        | u32::from(coordinate);
                    let value = slice.entry(key).or_default();
                    *value = value.add(coefficient, p);
                };
                for &(r, axis, bracket) in &incoming[g] {
                    let coefficient = common.multiply(bracket, p);
                    add(r * 32 + f, axis, coefficient);
                    if r == f {
                        add(CUBIC_PLAN_PAIRS - 1, axis, coefficient.negate(p));
                    }
                }
                for &(r, axis, bracket) in &incoming[f] {
                    add(r * 32 + g, axis, common.multiply(bracket, p));
                }
            }
        }
        let mut cursor = slice.into_iter().peekable();
        for pair in 0..CUBIC_PLAN_PAIRS {
            offsets.push(u32::try_from(entries.len()).map_err(|_| "cubic plan exceeds u32")?);
            while cursor
                .peek()
                .is_some_and(|(key, _)| (*key >> 18) as usize == pair)
            {
                let (key, value) = cursor.next().unwrap();
                if !value.is_zero() {
                    entries.push(CubicPlanEntry {
                        real: lift(value.real)?,
                        imaginary: lift(value.imaginary)?,
                        coordinate: (key & 0x1fff) as u16,
                        axis: ((key >> 14) & 15) as u8,
                        sector: ((key >> 13) & 1) as u8,
                    });
                }
            }
        }
        if cursor.next().is_some() {
            return Err("unpartitioned cubic plan entry".to_string());
        }
    }
    offsets.push(u32::try_from(entries.len()).map_err(|_| "cubic plan exceeds u32")?);
    Ok(CubicSketchPlan { offsets, entries })
}

/// Low-volume parity oracle using the corrected primal gauge and hook
/// tables. Returns the coefficient of the ordinary commuting cubic.
/// The translation table is treated as the anticommutator, so the
/// Weyl-contraction coefficient uses half of its entries.
#[cfg(any(test, feature = "fk-primal-p3"))]
pub(crate) fn accumulate_primal_cubic_hook(
    static_data: &ModularFxStaticData,
    terms: &[RecoupledSourceTerm],
) -> Result<BTreeMap<CubicHookRow, GaussianResidue>, String> {
    accumulate(static_data, &primal_bracket()?, terms)
}

fn accumulate(
    static_data: &ModularFxStaticData,
    anticommutator: &BracketTable,
    terms: &[RecoupledSourceTerm],
) -> Result<BTreeMap<CubicHookRow, GaussianResidue>, String> {
    accumulate_using(static_data, anticommutator, terms, balanced_events)
}

fn accumulate_using(
    static_data: &ModularFxStaticData,
    anticommutator: &BracketTable,
    terms: &[RecoupledSourceTerm],
    visit: impl Fn(u32, u8, u8, &mut dyn FnMut(u32, u8, u8, i8)),
) -> Result<BTreeMap<CubicHookRow, GaussianResidue>, String> {
    let prime = static_data.prime;
    let inverse_two = prime.div_ceil(2);
    let mut rows = BTreeMap::<CubicHookRow, GaussianResidue>::new();
    for source in terms {
        let [p0, p1] = source.momentum_pair;
        if p0 > p1
            || p1 >= 11
            || source.free_spinor >= 32
            || source.exterior_mask.count_ones() != 12
            || source.coefficient == 0
        {
            return Err("invalid cubic hook source".into());
        }
        let scaling = i128_mod(source.coefficient, prime);
        for degree in 0..GAUGE_DEGREE_COUNT {
            for gauge in &static_data.gauge_by_degree_and_free_spinor
                [degree * 32 + usize::from(source.free_spinor)]
            {
                for target in &static_data.target {
                    let slot =
                        usize::from(target.vector_weight) * 32 + usize::from(target.spinor_weight);
                    let start = static_data.template_offsets[slot] as usize;
                    let end = static_data.template_offsets[slot + 1] as usize;
                    let gauge_scale = gauge
                        .coefficient
                        .scale(scaling, prime)
                        .scale(target.coefficient, prime)
                        .scale(inverse_two, prime);
                    for template in &static_data.templates[start..end] {
                        let common = gauge_scale.multiply(template.coefficient, prime);
                        if common.is_zero() {
                            continue;
                        }
                        visit(
                            source.exterior_mask,
                            gauge.derivative_spinor,
                            template.derivative_spinor,
                            &mut |mask, a, b, sign| {
                                for (axis, &(re, im)) in anticommutator[usize::from(a)]
                                    [usize::from(b)]
                                .iter()
                                .enumerate()
                                {
                                    if re == 0 && im == 0 {
                                        continue;
                                    }
                                    let v = common.multiply(
                                        GaussianResidue {
                                            real: i128_mod(i128::from(re), prime),
                                            imaginary: i128_mod(i128::from(im), prime),
                                        },
                                        prime,
                                    );
                                    let v = if sign < 0 { v.negate(prime) } else { v };
                                    let mut momentum = [p0, p1, axis as u8];
                                    momentum.sort_unstable();
                                    let row = CubicHookRow {
                                        gauge_degree: degree as u8,
                                        momentum,
                                        sector: template.sector,
                                        output_coordinate: template.output_coordinate,
                                        exterior_mask: mask,
                                    };
                                    let combined =
                                        rows.get(&row).copied().unwrap_or_default().add(v, prime);
                                    if combined.is_zero() {
                                        rows.remove(&row);
                                    } else {
                                        rows.insert(row, combined);
                                    }
                                }
                            },
                        );
                    }
                }
            }
        }
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eleven_dimensional_second_momentum_gpu::{
        FxTemplateEntry, GPU_FX_PRIMES, GaugeEntry, TargetEntry,
    };

    fn diagnostic_bracket(a: u8, b: u8) -> i64 {
        let [a, b] = [a.min(b), a.max(b)].map(i64::from);
        (a + 1) * (2 * b + 3) - 5
    }

    fn add(rows: &mut BTreeMap<u32, i64>, mask: u32, value: i64) {
        let entry = rows.entry(mask).or_default();
        *entry += value;
        if *entry == 0 {
            rows.remove(&mask);
        }
    }

    // Independent ascending ordered-word normalizer. At one contraction,
    // exchanges use 2B, diagonal squares use B, and lower orders are dropped.
    fn ordered(word: Vec<u8>, sign: i64, translated: bool, expected: &mut BTreeMap<u32, i64>) {
        for at in 0..word.len().saturating_sub(1) {
            let a = word[at];
            let b = word[at + 1];
            if a < b {
                continue;
            }
            if !translated {
                let mut reduced = word.clone();
                reduced.drain(at..at + 2);
                let factor = if a == b { 1 } else { 2 };
                ordered(
                    reduced,
                    sign * factor * diagnostic_bracket(a, b),
                    true,
                    expected,
                );
            }
            if a != b {
                let mut swapped = word;
                swapped.swap(at, at + 1);
                ordered(swapped, -sign, translated, expected);
            }
            return;
        }
        if translated {
            let mask = word.into_iter().fold(0, |mask, bit| mask | (1 << bit));
            add(expected, mask, sign);
        }
    }

    fn permute(
        remaining: &[u8],
        word: &mut Vec<u8>,
        sign: i64,
        g: u8,
        expected: &mut BTreeMap<u32, i64>,
    ) {
        if remaining.is_empty() {
            let mut full = word.clone();
            full.push(g);
            ordered(full, sign, false, expected);
            return;
        }
        for index in 0..remaining.len() {
            let mut tail = remaining.to_vec();
            word.push(tail.remove(index));
            permute(
                &tail,
                word,
                if index % 2 == 0 { sign } else { -sign },
                g,
                expected,
            );
            word.pop();
        }
    }

    #[test]
    fn complete_one_contraction_weyl_symbol_matches_antisymmetrized_ordered_words() {
        for mask in (0..16_u32).filter(|mask| mask.count_ones() % 2 == 0) {
            let source: Vec<u8> = (0..4).filter(|i| mask & (1 << i) != 0).collect();
            let factorial = (1..=source.len() as i64).product::<i64>();
            for g in 0..5 {
                for f in 0..5 {
                    let mut expected = BTreeMap::new();
                    // Compare -D_f Q(source) D_g, so the archived outer wedge
                    // convention and the tested symbol have the same sign.
                    permute(&source, &mut vec![f], -1, g, &mut expected);
                    let mut actual = BTreeMap::new();
                    balanced_events(mask, g, f, &mut |output, a, b, sign| {
                        add(
                            &mut actual,
                            output,
                            i64::from(sign) * diagnostic_bracket(a, b) * factorial,
                        );
                    });
                    // A Weyl symbol itself gains a one-contraction piece on
                    // conversion of its degree-(n+2) wedge to ordered form.
                    // Subtract precisely that contribution from the oracle.
                    if let Some(g_sign) = right_wedge_sign(mask, usize::from(g)) {
                        let ag = mask | (1 << g);
                        if let Some(f_sign) = right_wedge_sign(ag, usize::from(f)) {
                            let wedge: Vec<_> =
                                (0..5).filter(|i| (ag | (1 << f)) & (1 << i) != 0).collect();
                            // Use only in-range wedge cases with length <= 5.
                            // Compute conversion by antisymmetrization without fixed ends.
                            fn antisym(
                                rest: &[u8],
                                prefix: &mut Vec<u8>,
                                sign: i64,
                                out: &mut BTreeMap<u32, i64>,
                            ) {
                                if rest.is_empty() {
                                    ordered(prefix.clone(), sign, false, out);
                                } else {
                                    for i in 0..rest.len() {
                                        let mut tail = rest.to_vec();
                                        prefix.push(tail.remove(i));
                                        antisym(
                                            &tail,
                                            prefix,
                                            if i % 2 == 0 { sign } else { -sign },
                                            out,
                                        );
                                        prefix.pop();
                                    }
                                }
                            }
                            let mut conversion = BTreeMap::new();
                            antisym(&wedge, &mut Vec::new(), 1, &mut conversion);
                            let denom = (source.len() as i64 + 1) * (source.len() as i64 + 2);
                            for (row, coefficient) in conversion {
                                let numerator = coefficient * i64::from(g_sign * f_sign);
                                assert_eq!(numerator % denom, 0);
                                add(&mut expected, row, -numerator / denom);
                            }
                        }
                    }
                    assert_eq!(actual, expected, "mask={mask}, g={g}, f={f}");
                }
            }
        }
    }

    #[test]
    fn complete_cubic_hook_cancels_distinct_split_momentum_routes() {
        for prime in GPU_FX_PRIMES {
            let one = GaussianResidue {
                real: 1,
                imaginary: 0,
            };
            let mut data = ModularFxStaticData {
                prime,
                gauge_by_degree_and_free_spinor: vec![Vec::new(); GAUGE_DEGREE_COUNT * 32],
                target: vec![TargetEntry {
                    vector_weight: 0,
                    spinor_weight: 0,
                    coefficient: 1,
                }],
                template_offsets: vec![1; 11 * 32 + 1],
                templates: vec![FxTemplateEntry {
                    derivative_spinor: 13,
                    sector: 1,
                    output_coordinate: 456,
                    coefficient: one,
                }],
                semantic_sha256: String::new(),
            };
            data.template_offsets[0] = 0;
            for (free, derivative) in [(0, 14), (1, 15)] {
                data.gauge_by_degree_and_free_spinor[usize::from(free)].push(GaugeEntry {
                    free_spinor: free,
                    derivative_spinor: derivative,
                    coefficient: one,
                });
            }
            let mut bracket = vec![vec![[(0, 0); 11]; 32]; 32];
            for (derivative, axis) in [(14, 2), (15, 0)] {
                bracket[13][derivative][axis] = (2, 0);
                bracket[derivative][13][axis] = (2, 0);
            }
            let source = RecoupledSourceTerm {
                momentum_pair: [0, 1],
                free_spinor: 0,
                exterior_mask: 0xfff,
                coefficient: 7,
            };
            let other = RecoupledSourceTerm {
                momentum_pair: [1, 2],
                free_spinor: 1,
                coefficient: -7,
                ..source
            };
            let output = accumulate(&data, &bracket, &[source]).unwrap();
            let expected = CubicHookRow {
                gauge_degree: 0,
                momentum: [0, 1, 2],
                sector: 1,
                output_coordinate: 456,
                exterior_mask: 0xfff,
            };
            assert_eq!(
                output,
                BTreeMap::from([(expected, one.scale(prime - 7, prime))])
            );
            assert!(
                accumulate(&data, &bracket, &[source, other])
                    .unwrap()
                    .is_empty()
            );
        }
    }

    #[test]
    fn cubic_ordinals_and_sketch_ignore_the_distinguished_contraction_axis() {
        let mut lex = 0;
        for a in 0..11 {
            for b in a..11 {
                for c in b..11 {
                    let row = CubicHookRow {
                        gauge_degree: 5,
                        momentum: [a, b, c],
                        sector: 1,
                        output_coordinate: 456,
                        exterior_mask: 0xfff,
                    };
                    let assigned = cubic_hook_sketch_assignment(row).unwrap();
                    assert!(assigned.0 < CUBIC_HOOK_SKETCH_ROWS);
                    for momentum in [[a, b, c], [b, c, a], [a, c, b], [c, b, a]] {
                        assert_eq!(cubic_ordinal(momentum), Some(lex));
                        assert_eq!(
                            cubic_hook_sketch_assignment(CubicHookRow { momentum, ..row }).unwrap(),
                            assigned
                        );
                    }
                    lex += 1;
                }
            }
        }
        assert_eq!(lex, CUBIC_MONOMIAL_COUNT);
        assert_eq!(cubic_ordinal([3, 6, 11]), None);
    }

    #[cfg(feature = "fk-primal-p3")]
    #[test]
    fn complete_cubic_hook_matches_sequential_primal_templates_at_three_primes() {
        fn direct(mask: u32, g: u8, f: u8, emit: &mut dyn FnMut(u32, u8, u8, i8)) {
            contraction_then_wedge(mask, g, f, emit);
            let Some(wedge_sign) = right_wedge_sign(mask, usize::from(g)) else {
                return;
            };
            let with_g = mask | (1 << g);
            for r in 0..32_u8 {
                if let Some(sign) = right_contraction_sign(with_g, usize::from(r)) {
                    emit(with_g ^ (1 << r), r, f, -(sign as i8) * wedge_sign);
                }
            }
        }

        let terms = [
            RecoupledSourceTerm {
                momentum_pair: [0, 1],
                free_spinor: 0,
                exterior_mask: 0xfff,
                coefficient: 7,
            },
            RecoupledSourceTerm {
                momentum_pair: [1, 2],
                free_spinor: 31,
                exterior_mask: 0xfff00000,
                coefficient: -11,
            },
            RecoupledSourceTerm {
                momentum_pair: [5, 5],
                free_spinor: 19,
                exterior_mask: 0xaaa00555,
                coefficient: 13,
            },
        ];
        let bracket = primal_bracket().unwrap();
        for prime in GPU_FX_PRIMES {
            let data = ModularFxStaticData::build(prime).unwrap();
            let actual = accumulate_primal_cubic_hook(&data, &terms).unwrap();
            let expected = accumulate_using(&data, &bracket, &terms, direct).unwrap();
            let inner = accumulate_using(&data, &bracket, &terms, contraction_then_wedge).unwrap();
            assert_eq!(actual, expected);
            assert_ne!(actual, inner);
            for sector in 0..2 {
                assert!(actual.keys().any(|row| row.sector == sector));
            }
            assert!(
                actual
                    .keys()
                    .all(|row| row.exterior_mask.count_ones() == 12)
            );
            eprintln!(
                "prime={prime} complete_rows={} inner_rows={}",
                actual.len(),
                inner.len()
            );
        }
    }

    #[cfg(feature = "fk-primal-p3")]
    #[test]
    fn complete_cubic_hook_packs_common_cuda_plan_and_oracle_fixture() {
        use std::io::{BufWriter, Write};

        let masks = [0xfff, 0xfff00000, 0xaaa00555, 0x800007ff];
        let pairs = [[0, 1], [1, 2], [5, 5], [2, 10]];
        let free_spinors = [0, 31, 19, 4];
        let weights = [[7_i32, 0, -7], [-11, 11, 11], [13, -13, -13], [19, 23, -19]];
        let mut common_plan = None;
        let mut expected = Vec::new();
        for prime in GPU_FX_PRIMES {
            let data = ModularFxStaticData::build(prime).unwrap();
            let plan = build_primal_cubic_sketch_plan(&data).unwrap();
            if let Some(previous) = &common_plan {
                assert_eq!(&plan, previous);
            } else {
                common_plan = Some(plan);
            }
            for column in 0..3 {
                let source = (0..masks.len())
                    .filter(|&i| weights[i][column] != 0)
                    .map(|i| RecoupledSourceTerm {
                        momentum_pair: pairs[i],
                        free_spinor: free_spinors[i],
                        exterior_mask: masks[i],
                        coefficient: i128::from(weights[i][column]),
                    })
                    .collect::<Vec<_>>();
                let mut sketch = vec![GaussianResidue::zero(); CUBIC_HOOK_SKETCH_ROWS];
                for (row, value) in accumulate_primal_cubic_hook(&data, &source).unwrap() {
                    let (index, sign) = cubic_hook_sketch_assignment(row).unwrap();
                    let value = if sign < 0 { value.negate(prime) } else { value };
                    sketch[index] = sketch[index].add(value, prime);
                }
                assert!(sketch.iter().any(|value| !value.is_zero()));
                expected.extend(sketch);
            }
        }
        let plan = common_plan.unwrap();
        let identity = (0..(GAUGE_DEGREE_COUNT * 32))
            .map(|i| {
                let offset = i * CUBIC_PLAN_PAIRS + CUBIC_PLAN_PAIRS - 1;
                plan.offsets[offset + 1] - plan.offsets[offset]
            })
            .sum::<u32>();
        assert!(identity > 0);
        eprintln!(
            "complete cubic entries={} identity={} max_abs={}",
            plan.entries.len(),
            identity,
            plan.entries
                .iter()
                .flat_map(|e| [e.real.unsigned_abs(), e.imaginary.unsigned_abs()])
                .max()
                .unwrap()
        );
        let Some(path) = std::env::var_os("ADYNKRA_CUBIC_HOOK_GPU_FIXTURE") else {
            return;
        };
        let mut file = BufWriter::new(std::fs::File::create(path).unwrap());
        file.write_all(b"ADCHGPU1").unwrap();
        for n in [
            plan.offsets.len(),
            plan.entries.len(),
            masks.len(),
            3,
            CUBIC_HOOK_SKETCH_ROWS,
        ] {
            file.write_all(&u32::try_from(n).unwrap().to_le_bytes())
                .unwrap();
        }
        for off in plan.offsets {
            file.write_all(&off.to_le_bytes()).unwrap();
        }
        for entry in plan.entries {
            file.write_all(&entry.real.to_le_bytes()).unwrap();
            file.write_all(&entry.imaginary.to_le_bytes()).unwrap();
            file.write_all(&entry.coordinate.to_le_bytes()).unwrap();
            file.write_all(&[entry.axis, entry.sector]).unwrap();
        }
        for i in 0..masks.len() {
            let [left, right] = pairs[i];
            let metadata =
                u32::from(left) | (u32::from(right) << 4) | (u32::from(free_spinors[i]) << 8);
            file.write_all(&masks[i].to_le_bytes()).unwrap();
            file.write_all(&metadata.to_le_bytes()).unwrap();
            for prime in GPU_FX_PRIMES {
                for w in weights[i] {
                    file.write_all(&i128_mod(i128::from(w), prime).to_le_bytes())
                        .unwrap();
                }
            }
        }
        for v in expected {
            file.write_all(&v.real.to_le_bytes()).unwrap();
            file.write_all(&v.imaginary.to_le_bytes()).unwrap();
        }
        file.flush().unwrap();
    }
}
