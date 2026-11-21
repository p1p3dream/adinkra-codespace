//! Exact combined PBW emitter. The declared source includes the auxiliary
//! spinor two-form; it is not the frozen 320-only geometry.
use super::*;
use crate::eleven_dimensional_h_hat_jet::canonical_gamma_traceless_frame_basis;
use crate::eleven_dimensional_target_equation_complex::{TargetSector, target_sector_complex};

const PLAN_SHA256: &str = "39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80";
const H_DIM: usize = 320;
pub(crate) const SOURCE_DIM: usize = H_DIM + 1 + 55 * S;
const EXTRA_METRIC_DIM: usize = V * (V + 1) / 2 - 1;
pub(crate) const TRACE_RELEASED_SOURCE_DIM: usize = SOURCE_DIM + EXTRA_METRIC_DIM + S;
pub(crate) const ORDINARY_GAUGE_DIM: usize = V + 55 + S;
pub(crate) const SOURCE_GAUGE_DIM: usize = ORDINARY_GAUGE_DIM + V;
const OLD_SOURCE_DIM: usize = H_DIM + 1;
const INDEPENDENT_A3_DIM: usize = V * (V - 1) * (V - 2) / 6;
const GLOBAL_ORDINARY_SOURCE_DIM: usize = OLD_SOURCE_DIM + EXTRA_METRIC_DIM + INDEPENDENT_A3_DIM + V * S;
const GLOBAL_ORDINARY_POTENTIAL_DIM: usize = EXTRA_METRIC_DIM + 1 + INDEPENDENT_A3_DIM + V*S;

#[derive(Clone, Copy)]
struct Template {
    output: usize,
    kind: usize,
    k: usize,
    l: usize,
    vector: usize,
    axis: usize,
    coefficient: i64,
}

#[derive(Clone, Copy)]
struct Atom {
    spin: usize,
    word: u32,
    axis: usize, // zero means absent; otherwise momentum index plus one
    c: i64,
}

#[derive(Default)]
struct Input {
    dual_h: [Vec<Atom>; V],
    scale: Vec<Atom>,
}

pub(crate) struct StrictTypedA3Plan {
    terms: Vec<Template>,
    gamma_c: Vec<[(usize, i64); S]>,
}

pub(crate) struct FullTraceCompensatedPotential {
    pub metric: LocalColumn,
    pub matter: TraceCompensatedColumn,
}

pub(crate) struct FullTraceCompensatedCurvature {
    pub riemann: LocalColumn,
    pub matter: TraceCompensatedCurvatureColumn,
}

fn append(word: u32, d: usize) -> u32 {
    (word << 6) | (d as u32 + 1)
}

fn attach(left: u32, right: u32) -> u32 {
    // Source registers can contain more than one D. Shift by the full
    // right word's width, not just one label, to keep the two PBW words
    // disjoint before normal ordering.
    let bits = (u32::BITS - right.leading_zeros()).div_ceil(6) * 6;
    assert!(
        bits < u32::BITS && left <= (u32::MAX >> bits),
        "PBW word exceeds five packed D labels"
    );
    (left << bits) | right
}

fn canonical_word(mut word: u32) -> Result<CanonicalSuperPolynomial, String> {
    let mut out = CanonicalSuperPolynomial::scalar(ExactQi::one());
    while word != 0 {
        let d = ((word & 63) - 1) as usize;
        out = left_multiply_d(d, &out)?;
        word >>= 6;
    }
    Ok(out)
}

fn emit(
    out: &mut LocalColumn,
    cache: &mut BTreeMap<u32, CanonicalSuperPolynomial>,
    row: usize,
    word: u32,
    axes: [usize; 2],
    factor: &ExactQi,
) -> Result<(), String> {
    if factor.is_zero() {
        return Ok(());
    }
    if !cache.contains_key(&word) {
        cache.insert(word, canonical_word(word)?);
    }
    for (m, c) in &cache[&word].terms {
        let mut w = m.clone();
        for a in axes {
            if a != 0 {
                w.momentum = w.momentum.multiply_variable(a - 1)?;
            }
        }
        coefficient(out, row, &w, factor.multiply(c));
    }
    Ok(())
}

impl StrictTypedA3Plan {
    /// Bind the Lorentz contraction table to the completed strict gauge audit.
    pub(crate) fn from_bytes(raw: &[u8]) -> Result<Self, String> {
        if format!("{:x}", Sha256::digest(raw)) != PLAN_SHA256 || raw.get(..8) != Some(b"FKSTRA31")
        {
            return Err("strict typed three-form coefficient plan hash mismatch".into());
        }
        let integer = |b: &[u8]| i32::from_le_bytes(b.try_into().unwrap());
        let n = integer(&raw[8..12]) as usize;
        if n != 45_705 || raw.len() != 12 + 28 * n {
            return Err("strict typed three-form coefficient plan size mismatch".into());
        }
        let mut terms = Vec::with_capacity(n);
        for record in raw[12..].chunks_exact(28) {
            let r: [i32; 7] = std::array::from_fn(|j| integer(&record[4 * j..4 * j + 4]));
            let output = form_layout(3).mask_to_index[r[0] as usize]
                .ok_or("strict plan target is not a three-form")?;
            let (kind, k, l, vector, axis) = (
                r[1] as usize,
                r[2] as usize,
                r[3] as usize,
                r[4] as usize,
                r[5] as usize,
            );
            if k >= (1 << V)
                || l >= (1 << V)
                || !matches!(
                    (kind, vector, axis),
                    (0, 0..=10, 11) | (1, 0..=10, 0..=10) | (2, 11, 11)
                )
            {
                return Err("strict plan field is out of range".into());
            }
            terms.push(Template {
                output,
                kind,
                k,
                l,
                vector,
                axis,
                coefficient: i64::from(r[6]),
            });
        }
        let charge = real_charge();
        let gc = gamma_columns();
        let gamma_c = (0usize..(1 << V))
            .map(|mask| {
                std::array::from_fn(|from| {
                    let mut to = (0..S).find(|&r| charge[r][from] != 0).unwrap();
                    let mut sign = i64::from(charge[to][from]);
                    for a in (0..V).rev().filter(|&a| mask & (1 << a) != 0) {
                        let (i, z) = gc[a][to];
                        to = i;
                        sign *= z * lorentz_sign(a);
                    }
                    (to, sign)
                })
            })
            .collect();
        Ok(Self { terms, gamma_c })
    }

    fn threeform(&self, input: &Input, only: Option<&[usize]>) -> Result<LocalColumn, String> {
        // Collect integer raw-word coefficients before invoking exact PBW.
        // This avoids constructing millions of rational intermediate terms.
        let mut pending = BTreeMap::<(usize, u32, usize, usize, bool), i64>::new();
        for t in &self.terms {
            if only.is_some_and(|rows| !rows.contains(&t.output)) {
                continue;
            }
            let mut add = |atom: &Atom, before: u32, momentum: usize, imaginary: bool, c: i64| {
                let axes = [atom.axis.min(momentum), atom.axis.max(momentum)];
                let word = attach(before, atom.word);
                *pending
                    .entry((t.output, word, axes[0], axes[1], imaginary))
                    .or_default() += c * atom.c * t.coefficient;
            };
            if t.kind == 2 {
                for a in &input.scale {
                    for s in 0..S {
                        let (d, c) = self.gamma_c[t.k][s];
                        // The strict-potential certificate uses a legacy
                        // scalar with variation 11 q_b on the 11K input.
                        // The metric scalar here has variation p_b, so
                        // Psi_legacy=(11 i/2) Psi_metric.
                        add(a, append(append(0, d), s), 0, true, 11 * c);
                    }
                }
                continue;
            }
            for a in &input.dual_h[t.vector] {
                let (f, cf) = self.gamma_c[t.l][a.spin];
                if t.kind == 1 {
                    add(a, append(0, f), t.axis + 1, true, cf);
                } else {
                    for e in 0..S {
                        let (d, cd) = self.gamma_c[t.k][e];
                        add(a, append(append(append(0, d), e), f), 0, false, 2 * cf * cd);
                    }
                }
            }
        }
        let mut cache = BTreeMap::new();
        let mut out = LocalColumn::new();
        for ((row, word, a, b, imaginary), c) in pending {
            if c != 0 {
                let q = if imaginary {
                    ExactQi::i()
                } else {
                    ExactQi::one()
                };
                emit(
                    &mut out,
                    &mut cache,
                    row,
                    word,
                    [a, b],
                    &q.scaled(&rr(c, 2)),
                )?;
            }
        }
        Ok(out)
    }

    /// 320 typed frame columns, the independent scale, and 1760 columns in
    /// form-major order in the independent trace-compensated source.
    pub(crate) fn source_column(
        &self,
        col: usize,
    ) -> Result<FullTraceCompensatedPotential, String> {
        if col >= SOURCE_DIM {
            return Err("combined physical source column out of range".into());
        }
        if col > H_DIM {
            return Ok(FullTraceCompensatedPotential {
                metric: LocalColumn::new(),
                matter: trace_compensated_source_column(col - H_DIM - 1)?,
            });
        }
        let input = Input::basis(col);
        Ok(FullTraceCompensatedPotential {
            metric: metric(&input)?,
            matter: from_potential_and_connection(
                self.threeform(&input, None)?,
                LocalColumn::new(),
            )?,
        })
    }
}

impl Input {
    fn basis(column: usize) -> Self {
        let mut out = Self::default();
        if column == H_DIM {
            out.scale.push(Atom {
                spin: 0,
                word: 0,
                axis: 0,
                c: 1,
            });
        } else {
            let charge = real_charge();
            for (slot, q) in &canonical_gamma_traceless_frame_basis()[column] {
                assert_eq!(q.imaginary, r(0));
                assert_eq!(*q.real.denom(), 1);
                let fund = slot / V;
                let vector = slot % V;
                let spin = (0..S).find(|&d| charge[d][fund] != 0).unwrap();
                out.dual_h[vector].push(Atom {
                    spin,
                    word: 0,
                    axis: 0,
                    c: q.real.numer() * i64::from(charge[spin][fund]),
                });
            }
        }
        out
    }

    fn xi_scaled(b: usize) -> Self {
        let mut out = Self::default();
        let gc = gamma_columns();
        for v in 0..V {
            for spin in 0..S {
                let (s, f) = gc[v][spin];
                let (d, g) = gc[b][s];
                let c = 11 * i64::from(b == v) - lorentz_sign(b) * f * g;
                if c != 0 {
                    out.dual_h[v].push(Atom {
                        spin,
                        word: append(0, d),
                        axis: 0,
                        c,
                    });
                }
            }
        }
        out.scale.push(Atom {
            spin: 0,
            word: 0,
            axis: b + 1,
            c: 1,
        });
        out
    }
}

/// The 98 ordinary gauge columns followed by the eleven auxiliary parameter
/// columns that implement B -> B - p wedge v in the local source resolution.
pub(crate) fn gauge_column(col: usize) -> Result<LocalColumn, String> {
    if col >= SOURCE_GAUGE_DIM {
        return Err("combined source gauge column out of range".into());
    }
    let mut out = LocalColumn::new();
    if col < V {
        let x = Input::xi_scaled(col);
        let charge = real_charge();
        let mut cache = BTreeMap::new();
        let factor = rr(-lorentz_sign(col), 11);
        for v in 1..V {
            for a in &x.dual_h[v] {
                let mut found = false;
                for s in 0..S {
                    let c = i64::from(charge[a.spin][s]); // C^{-1}=C^T
                    if c != 0 {
                        assert!(!found);
                        found = true;
                        emit(
                            &mut out,
                            &mut cache,
                            (v - 1) * S + s,
                            a.word,
                            [0, 0],
                            &ExactQi::from_integer(a.c * c).scaled(&factor),
                        )?;
                    }
                }
                assert!(found);
            }
        }
        emit(
            &mut out,
            &mut cache,
            H_DIM,
            0,
            [col + 1, 0],
            &ExactQi::one().scaled(&factor),
        )?;
        return Ok(out);
    }
    let offset = H_DIM + 1;
    if col < ORDINARY_GAUGE_DIM {
        let g = if col < V + 55 {
            trace_compensated_b_gauge_column(col - V)?
        } else {
            trace_compensated_epsilon_gauge_column(col - V - 55)?
        };
        for ((row, m), x) in g {
            coefficient(&mut out, offset + row, &m, x);
        }
        return Ok(out);
    }
    let v = col - ORDINARY_GAUGE_DIM;
    for a in 0..V {
        if a == v {
            continue;
        }
        let pair = form_layout(2).mask_to_index[(1 << a) | (1 << v)].unwrap();
        let c = if a < v { -1 } else { 1 };
        for ((row, mut m), x) in trace_compensated_b_gauge_column(pair)? {
            m.momentum = m.momentum.multiply_variable(a)?;
            coefficient(&mut out, offset + row, &m, x.scaled(&r(c)));
        }
    }
    Ok(out)
}

fn metric(input: &Input) -> Result<LocalColumn, String> {
    let mut coords = [[0usize; V]; V];
    let mut row = 0;
    for a in 0..V {
        for b in a..V {
            coords[a][b] = row;
            coords[b][a] = row;
            row += 1;
        }
    }
    let operator = eq25_dh_to_bosonic_frame_operator();
    let mut cache = BTreeMap::new();
    let mut out = LocalColumn::new();
    for v in 0..V {
        for a in &input.dual_h[v] {
            for d in 0..S {
                let col = (d * S + a.spin) * V + v;
                for x in &operator.columns[col] {
                    assert_eq!(x.row % V, v);
                    let f = x.row / V;
                    let factor = -lorentz_sign(v) * (if f == v { 2 } else { 1 }) * a.c;
                    emit(
                        &mut out,
                        &mut cache,
                        coords[f][v],
                        attach(append(0, d), a.word),
                        [a.axis, 0],
                        &x.coefficient.scaled(&r(factor)),
                    )?;
                }
            }
        }
    }
    for a in &input.scale {
        for v in 0..V {
            emit(
                &mut out,
                &mut cache,
                coords[v][v],
                a.word,
                [a.axis, 0],
                &ExactQi::from_integer(-2 * lorentz_sign(v) * a.c),
            )?;
        }
    }
    Ok(out)
}

impl FullTraceCompensatedPotential {
    pub(crate) fn curvatures(&self) -> Result<FullTraceCompensatedCurvature, String> {
        let raw = &target_sector_complex(TargetSector::Graviton).curvature;
        let mut riemann = LocalColumn::new();
        for ((col, m), z) in &self.metric {
            for (o, t) in raw.column_terms(*col) {
                let mut word = m.clone();
                for (a, n) in t.monomial.exponents.iter().enumerate() {
                    for _ in 0..*n {
                        word.momentum = word.momentum.multiply_variable(a)?;
                    }
                }
                let c = ExactQi {
                    real: rr(t.real_numerator, t.real_denominator),
                    imaginary: rr(t.imaginary_numerator, t.imaginary_denominator),
                };
                coefficient(&mut riemann, o, &word, c.multiply(z));
            }
        }
        Ok(FullTraceCompensatedCurvature {
            riemann,
            matter: self.matter.curvatures()?,
        })
    }
}

fn constant_word() -> OrderedSuperderivativeMonomial {
    OrderedSuperderivativeMonomial {
        exterior_spinor_mask: 0,
        momentum: FormalMomentumMonomial::constant(),
    }
}

fn traceless_metric_column(suffix: usize) -> Result<LocalColumn, String> {
    let mut metric = LocalColumn::new();
    let constant = constant_word();
    let labels: Vec<(usize, usize)> = (0..V)
        .flat_map(|a| (a..V).map(move |b| (a, b)))
        .collect();
    let off_diagonal = V * (V - 1) / 2;
    if suffix >= EXTRA_METRIC_DIM {
        return Err("traceless metric column out of range".into());
    }
    if suffix < off_diagonal {
        let ordinal = labels
            .iter()
            .enumerate()
            .filter_map(|(i, (a, b))| (a != b).then_some(i))
            .nth(suffix)
            .ok_or("invalid traceless off-diagonal column")?;
        coefficient(&mut metric, ordinal, &constant, ExactQi::one());
    } else {
        let a = 1 + suffix - off_diagonal;
        let ordinal = labels
            .iter()
            .position(|p| *p == (a, a))
            .ok_or("invalid traceless diagonal column")?;
        coefficient(&mut metric, 0, &constant, ExactQi::one());
        coefficient(&mut metric, ordinal, &constant, ExactQi::one());
    }
    Ok(metric)
}

fn global_ordinary_column(
    plan: &StrictTypedA3Plan,
    index: usize,
) -> Result<FullTraceCompensatedPotential, String> {
    if index < OLD_SOURCE_DIM {
        return global_frozen_potential(plan, index);
    }
    if index >= GLOBAL_ORDINARY_SOURCE_DIM {
        return Err("global ordinary source column out of range".into());
    }
    let mut suffix = index - OLD_SOURCE_DIM;
    let mut out = FullTraceCompensatedPotential {
        metric: LocalColumn::new(),
        matter: TraceCompensatedColumn::default(),
    };
    if suffix < EXTRA_METRIC_DIM {
        out.metric = traceless_metric_column(suffix)?;
    } else {
        suffix -= EXTRA_METRIC_DIM;
        if suffix < INDEPENDENT_A3_DIM {
            coefficient(&mut out.matter.threeform_potential, suffix, &constant_word(), ExactQi::one());
        } else {
            coefficient(&mut out.matter.gravitino_potential, suffix - INDEPENDENT_A3_DIM, &constant_word(), ExactQi::one());
        }
    }
    Ok(out)
}

fn charged_derivative_of_threeform(
    a3: &LocalColumn,
) -> Result<BTreeMap<OrderedSuperderivativeMonomial, SpinForm>, String> {
    let mut derived = BTreeMap::<OrderedSuperderivativeMonomial, SpinForm>::new();
    for ((row, m), value) in a3 {
        let p = CanonicalSuperPolynomial { terms: BTreeMap::from([(m.clone(), value.clone())]) };
        for d in 0..S {
            for (w, z) in left_multiply_d(d, &p)?.terms {
                add_sparse(derived.entry(w).or_default(), row * S + d, z);
            }
        }
    }
    for terms in derived.values_mut() {
        *terms = charge_transport(terms, -1);
    }
    Ok(derived)
}

fn global_frozen_potential(
    plan: &StrictTypedA3Plan,
    index: usize,
) -> Result<FullTraceCompensatedPotential, String> {
    let input = Input::basis(index);
    let h = metric(&input)?;
    let a = plan.threeform(&input, None)?;
    let mut psi = LocalColumn::new();
    // On spinor one-forms, T^2 W^2 = 144 I + 36 W T, and W T acts
    // with eigenvalues 0 and 11. Apply -4 (T^2 W^2)^(-1) T^2 without
    // constructing the two unused primitive projections.
    for (m, values) in charged_derivative_of_threeform(&a)? {
        let b = act::<false>(&act::<false>(&values, 3), 2);
        let wt = act::<true>(&act::<false>(&b, 1), 0);
        let mut rsp = scale(b, rr(-1,36));
        axpy(&mut rsp, &wt, rr(1,540));
        put_form(&mut psi, &m, rsp);
    }
    Ok(FullTraceCompensatedPotential {
        metric: h,
        matter: TraceCompensatedColumn {
            threeform_potential: a,
            gravitino_potential: psi,
            ..Default::default()
        },
    })
}

fn global_ordinary_gauge(index: usize) -> Result<LocalColumn, String> {
    if index < V {
        return gauge_column(index);
    }
    if index >= ORDINARY_GAUGE_DIM {
        return Err("global ordinary gauge column out of range".into());
    }
    let mut out = LocalColumn::new();
    let a3_offset = OLD_SOURCE_DIM + EXTRA_METRIC_DIM;
    let base = constant_word();
    if index < V + 55 {
        let seed = LocalColumn::from([((index - V, base), ExactQi::one())]);
        for ((row, m), z) in curl(&seed, 2, false)? {
            coefficient(&mut out, a3_offset + row, &m, z);
        }
    } else {
        let spin = index - V - 55;
        for axis in 0..V {
            let word = OrderedSuperderivativeMonomial {
                exterior_spinor_mask: 0,
                momentum: base.momentum.multiply_variable(axis)?,
            };
            coefficient(&mut out, a3_offset + INDEPENDENT_A3_DIM + axis * S + spin, &word, ExactQi::one());
        }
    }
    Ok(out)
}

fn ordered_product(
    left: &OrderedSuperderivativeMonomial,
    right: &OrderedSuperderivativeMonomial,
    value: ExactQi,
) -> Result<CanonicalSuperPolynomial, String> {
    let mut q = CanonicalSuperPolynomial {
        terms: BTreeMap::from([(right.clone(), value)]),
    };
    // Insert the rightmost label of the left factor first. Ordered PBW
    // exterior slots use descending derivative labels.
    for d in 0..S {
        if left.exterior_spinor_mask & (1 << d) != 0 {
            q = left_multiply_d(d, &q)?;
        }
    }
    for (axis, power) in left.momentum.exponents.iter().enumerate() {
        for _ in 0..*power {
            q = q.multiply_momentum(axis)?;
        }
    }
    Ok(q)
}

fn add_operator_times_scalar(
    output: &mut LocalColumn,
    offset: usize,
    left: &LocalColumn,
    scalar: &LocalColumn,
    sign: i64,
) -> Result<(), String> {
    for ((row, l), c) in left {
        for ((scalar_row, right), d) in scalar {
            debug_assert_eq!(*scalar_row, 0);
            for (m,z) in ordered_product(l, right, c.multiply(d).scaled(&r(sign)))?.terms {
                coefficient(output, offset + row, &m, z);
            }
        }
    }
    Ok(())
}

fn global_potential_section(
    p: &FullTraceCompensatedPotential,
    scale: &FullTraceCompensatedPotential,
) -> Result<LocalColumn, String> {
    let mut out = LocalColumn::new();
    let metric_labels: Vec<_> = (0..V).flat_map(|a| (a..V).map(move |b| (a,b))).collect();
    let mut scale_source = LocalColumn::new();
    let mut index_map = [None; V*(V+1)/2];
    let mut off_diag = 0;
    let off_count = V*(V-1)/2;
    for (i, &(a,b)) in metric_labels.iter().enumerate() {
        if a != b {
            index_map[i] = Some(OLD_SOURCE_DIM + off_diag);
            off_diag += 1;
        } else if a != 0 {
            index_map[i] = Some(OLD_SOURCE_DIM + off_count + a - 1);
        }
    }
    for ((row,w),value) in &p.metric {
        let (a,b) = metric_labels[*row];
        if a == b {
            coefficient(&mut scale_source, 0, w, value.scaled(&rr(-lorentz_sign(a),22)));
        }
        if let Some(j) = index_map[*row] {
            coefficient(&mut out, j, w, value.clone());
        }
    }
    for ((_,w),z) in &scale_source {
        coefficient(&mut out, H_DIM, w, z.clone());
        // h = -2 g Psi; remove the spatial diagonal part from the
        // requested metric before packing its traceless residual.
        for a in 1..V {
            coefficient(&mut out, OLD_SOURCE_DIM + off_count + a - 1, w, z.scaled(&r(2)));
        }
    }
    let a3_offset = OLD_SOURCE_DIM + EXTRA_METRIC_DIM;
    let psi_offset = a3_offset + INDEPENDENT_A3_DIM;
    for (offset, actual, old) in [
        (a3_offset, &p.matter.threeform_potential, &scale.matter.threeform_potential),
        (psi_offset, &p.matter.gravitino_potential, &scale.matter.gravitino_potential),
    ] {
        for ((row,w),z) in actual {
            coefficient(&mut out, offset + row, w, z.clone());
        }
        add_operator_times_scalar(&mut out, offset, old, &scale_source, -1)?;
    }
    Ok(out)
}

fn global_target_basis(index: usize) -> Result<FullTraceCompensatedPotential,String> {
    if index >= GLOBAL_ORDINARY_POTENTIAL_DIM {
        return Err("global ordinary potential section column out of range".into());
    }
    let metric_dim = EXTRA_METRIC_DIM + 1;
    let mut p = FullTraceCompensatedPotential {
        metric: LocalColumn::new(),
        matter: TraceCompensatedColumn::default(),
    };
    let (j, slot) = if index < metric_dim {
        (index, &mut p.metric)
    } else if index < metric_dim + INDEPENDENT_A3_DIM {
        (index - metric_dim, &mut p.matter.threeform_potential)
    } else {
        (index - metric_dim - INDEPENDENT_A3_DIM, &mut p.matter.gravitino_potential)
    };
    coefficient(slot, j, &constant_word(), ExactQi::one());
    Ok(p)
}

fn global_section_column(
    plan: &StrictTypedA3Plan,
    index: usize,
) -> Result<LocalColumn,String> {
    global_potential_section(&global_target_basis(index)?, &global_frozen_potential(plan,H_DIM)?)
}

fn global_invisible_from_col(
    frame: usize,
    frame_potential: &FullTraceCompensatedPotential,
    scale: &FullTraceCompensatedPotential,
) -> Result<LocalColumn,String> {
    let mut out = global_potential_section(frame_potential, scale)?;
    for v in out.values_mut() {
        *v = v.scaled(&r(-1));
    }
    coefficient(&mut out, frame, &constant_word(), ExactQi::one());
    Ok(out)
}

fn global_invisible_column(plan: &StrictTypedA3Plan, frame: usize) -> Result<LocalColumn,String> {
    if frame >= H_DIM {
        return Err("global ordinary invisible frame column out of range".into());
    }
    global_invisible_from_col(frame, &global_frozen_potential(plan,frame)?, &global_frozen_potential(plan,H_DIM)?)
}

// The gauge-invariant sum, not the curls of the separate Clifford bands.
fn global_auxiliary_curl(matter: &TraceCompensatedColumn) -> Result<LocalColumn, String> {
    let mut aux = LocalColumn::new();
    for (m, values) in charged_derivative_of_threeform(&matter.threeform_potential)? {
        put_form(&mut aux, &m, values);
    }
    for (m, values) in grade_rows(&matter.gravitino_potential) {
        let w2 = act::<true>(&act::<true>(&values, 1), 2);
        put_form(&mut aux, &m, scale(w2, rr(1, 4)));
    }
    curl(&aux, 3, true)
}

fn trace_released_append(
    suffix: usize,
) -> Result<(FullTraceCompensatedCurvature, LocalColumn), String> {
    let mut potential = FullTraceCompensatedPotential {
        metric: LocalColumn::new(),
        matter: TraceCompensatedColumn::default(),
    };
    let constant = constant_word();
    let mut extra = LocalColumn::new();
    if suffix < EXTRA_METRIC_DIM {
        potential.metric = traceless_metric_column(suffix)?;
    } else {
        let s = suffix - EXTRA_METRIC_DIM;
        if s >= S {
            return Err("trace-released source column out of range".into());
        }
        let seed = SpinForm::from([(s, ExactQi::one())]);
        let w = act::<true>(&seed, 0);
        let w3 = act::<true>(&act::<true>(&w, 1), 2);
        put_form(&mut potential.matter.gravitino_potential, &constant, w);
        let mut extra_potential = LocalColumn::new();
        put_form(&mut extra_potential, &constant, scale(w3, rr(1, 4)));
        extra = curl(&extra_potential, 3, true)?;
    }
    Ok((potential.curvatures()?, extra))
}

/// Stream a selected exact F or K column, or print only its size receipt.
/// The optional output is create-new so a prior certificate is not replaced.
pub(crate) fn run_cli(args: &[String]) -> Result<(), String> {
    use std::io::{BufWriter, Write};
    let global = args[1] == "adynkra-11d-global-ordinary-column";
    if !(args.len() == 5 || args.len() == 6)
        || !(matches!(args[3].as_str(), "F" | "K") || (global && matches!(args[3].as_str(), "L" | "S" | "Z"))) {
        return Err(
            "usage: adynkra-11d-{trace-compensated,trace-released,global-ordinary}-column PLAN F|K ORDINAL [out.ndjson] (global also accepts L, S, Z)".into(),
        );
    }
    let raw = fs::read(&args[2]).map_err(|e| e.to_string())?;
    let plan = StrictTypedA3Plan::from_bytes(&raw)?;
    let index: usize = args[4].parse().map_err(|_| "invalid column ordinal")?;
    let release = args[1] == "adynkra-11d-trace-released-column";
    let blocks = if global {
        if matches!(args[3].as_str(), "K" | "S" | "Z") {
            match args[3].as_str() {
                "K" => vec![("source_variation", global_ordinary_gauge(index)?)],
                "S" => vec![("source_section", global_section_column(&plan,index)?)],
                _ => vec![("source_invisible", global_invisible_column(&plan,index)?)],
            }
        } else {
            let col = global_ordinary_column(&plan, index)?;
            if args[3] == "L" {
                vec![("metric", col.metric), ("A3", col.matter.threeform_potential),
                    ("psi", col.matter.gravitino_potential)]
            } else {
                let f = col.curvatures()?;
                let aux = global_auxiliary_curl(&col.matter)?;
                vec![("riemann", f.riemann), ("G4", f.matter.fourform),
                    ("rarita", f.matter.rarita_curl), ("auxiliary_total", aux)]
            }
        }
    } else if args[3] == "K" {
        vec![("source_variation", gauge_column(index)?)]
    } else {
        let (f, extra) = if release && index >= SOURCE_DIM {
            trace_released_append(index - SOURCE_DIM)?
        } else {
            (plan.source_column(index)?.curvatures()?, LocalColumn::new())
        };
        let mut blocks = vec![
            ("riemann", f.riemann),
            ("G4", f.matter.fourform),
            ("rarita", f.matter.rarita_curl),
            ("primitive", f.matter.primitive_descendant),
        ];
        if release {
            blocks.push(("trace_nonprimitive", extra));
        }
        blocks
    };
    let counts: BTreeMap<_, _> = blocks.iter().map(|(k, v)| (*k, v.len())).collect();
    let mut summary = serde_json::json!({
        "schema":if global { "11d-global-ordinary-column-v1" } else if release { "11d-trace-released-column-v1" } else { "11d-trace-compensated-column-v1" },
        "scope":if global { "Globally split potential extension with total derived descendant correction; not the frozen source" } else if release { "Trace-released auxiliary source; not the frozen original source" } else { "Auxiliary-extended source; not the frozen original source" },
        "plan_sha256":PLAN_SHA256, "column":index, "map":args[3],
        "source_dimension":if global { GLOBAL_ORDINARY_SOURCE_DIM } else if release { TRACE_RELEASED_SOURCE_DIM } else { SOURCE_DIM },
        "source_parameter_dimension":if global { ORDINARY_GAUGE_DIM } else { SOURCE_GAUGE_DIM },
        "nonzero_entries":counts,
        "entry_fields":["block","row","D_mask","p_exponents","re_num","re_den","im_num","im_den"]
    });
    if global {
        summary["invisible_parameter_dimension"] = serde_json::json!(H_DIM);
    }
    if let Some(out) = args.get(5) {
        let f = fs::OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out)
            .map_err(|e| e.to_string())?;
        let mut out = BufWriter::new(f);
        writeln!(out, "{summary}").map_err(|e| e.to_string())?;
        for (key, block) in blocks {
            for ((row, word), value) in block {
                writeln!(
                    out,
                    "{}",
                    serde_json::json!([
                        key,
                        row,
                        word.exterior_spinor_mask,
                        word.momentum.exponents,
                        value.real.numer(),
                        value.real.denom(),
                        value.imaginary.numer(),
                        value.imaginary.denom()
                    ])
                )
                .map_err(|e| e.to_string())?;
            }
        }
        out.flush().map_err(|e| e.to_string())?;
    }
    println!("{summary}");
    Ok(())
}

#[cfg(test)]
#[path = "physical_fk_strict_fourform_primal.rs"]
mod strict_fourform_primal;

#[cfg(test)]
#[path = "physical_fk_strict_rarita_null.rs"]
mod strict_rarita_null;

#[cfg(test)]
#[path = "physical_fk_first_ordinary_gauge.rs"]
mod first_ordinary_gauge;

#[cfg(test)]
mod tests {
    use super::*;

    fn checked_plan() -> Option<StrictTypedA3Plan> {
        let path = std::env::var_os("ADYNKRA_FK_STRICT_A3_FORMAL_PLAN")?;
        let raw = fs::read(path).unwrap();
        let mut bad = raw.clone();
        bad[500] ^= 1;
        assert!(StrictTypedA3Plan::from_bytes(&bad).is_err());
        Some(StrictTypedA3Plan::from_bytes(&raw).unwrap())
    }

    fn target_gradient(sector: TargetSector, b: usize) -> LocalColumn {
        let mut out = LocalColumn::new();
        for (row, t) in target_sector_complex(sector).gauge.column_terms(b) {
            let mut w = FormalMomentumMonomial::constant();
            for (a, n) in t.monomial.exponents.iter().enumerate() {
                for _ in 0..*n {
                    w = w.multiply_variable(a).unwrap();
                }
            }
            coefficient(
                &mut out,
                row,
                &OrderedSuperderivativeMonomial {
                    exterior_spinor_mask: 0,
                    momentum: w,
                },
                ExactQi {
                    real: rr(t.real_numerator, t.real_denominator),
                    imaginary: rr(t.imaginary_numerator, t.imaginary_denominator),
                },
            );
        }
        out
    }

    fn evaluate_on_no_frame(
        coeffs: &LocalColumn,
        scale: &FullTraceCompensatedPotential,
        new: &[FullTraceCompensatedPotential],
    ) -> FullTraceCompensatedPotential {
        let mut out = FullTraceCompensatedPotential {
            metric: LocalColumn::new(),
            matter: TraceCompensatedColumn::default(),
        };
        for ((source,w),z) in coeffs {
            assert!(*source >= H_DIM);
            let col = if *source == H_DIM { scale } else { &new[source-OLD_SOURCE_DIM] };
            let value = LocalColumn::from([((0,w.clone()), z.clone())]);
            for (to, from) in [
                (&mut out.metric, &col.metric),
                (&mut out.matter.threeform_potential, &col.matter.threeform_potential),
                (&mut out.matter.gravitino_potential, &col.matter.gravitino_potential),
            ] {
                add_operator_times_scalar(to, 0, from, &value, 1).unwrap();
            }
        }
        out
    }

    fn exact_potentials(a: &FullTraceCompensatedPotential, b: &FullTraceCompensatedPotential) {
        assert_eq!(a.metric,b.metric);
        assert_eq!(a.matter.threeform_potential,b.matter.threeform_potential);
        assert_eq!(a.matter.gravitino_potential,b.matter.gravitino_potential);
    }

    #[test]
    fn global_ordinary_section_and_invisible_graph() {
        let Some(plan) = checked_plan() else { return; };
        let scale = global_frozen_potential(&plan,H_DIM).unwrap();
        let new: Vec<_> = (OLD_SOURCE_DIM..GLOBAL_ORDINARY_SOURCE_DIM)
            .map(|k| global_ordinary_column(&plan,k).unwrap()).collect();
        let mut count = 0;
        for i in 0..GLOBAL_ORDINARY_POTENTIAL_DIM {
            let unit = global_target_basis(i).unwrap();
            let got = global_potential_section(&unit,&scale).unwrap();
            exact_potentials(&unit,&evaluate_on_no_frame(&got,&scale,&new));
            count += got.len();
        }
        let mut tested = Vec::new();
        for frame in [0,319] {
            let old = global_frozen_potential(&plan,frame).unwrap();
            let mut got = global_invisible_from_col(frame,&old,&scale).unwrap();
            let key = (frame,constant_word());
            assert_eq!(got.remove(&key),Some(ExactQi::one()));
            let count_before = got.len();
            for z in got.values_mut() { *z = z.scaled(&r(-1)); }
            exact_potentials(&old,&evaluate_on_no_frame(&got,&scale,&new));
            tested.push([frame,count_before+1]);
        }
        // A traceful D-valued metric exercises the noncommuting old-scale
        // matter cancellation, irrespective of the frame trace convention.
        let mut synthetic = global_target_basis(0).unwrap();
        let d = OrderedSuperderivativeMonomial {exterior_spinor_mask:1, ..constant_word()};
        synthetic.metric = LocalColumn::from([((0,d), ExactQi::one())]);
        let section = global_potential_section(&synthetic,&scale).unwrap();
        let actual = evaluate_on_no_frame(&section,&scale,&new);
        exact_potentials(&synthetic,&actual);
        if let Some(path) = std::env::var_os("ADYNKRA_FK_GLOBAL_ORDINARY_SECTION_RECEIPT") {
            let payload = serde_json::json!({
                "schema":"11d-global-ordinary-native-section-and-invisible-graph-v1",
                "plan_sha256":PLAN_SHA256,
                "native_potential_section_columns_checked":GLOBAL_ORDINARY_POTENTIAL_DIM,
                "native_potential_section_nonzero_PBW_coefficients":count,
                "native_literal_frame_graph_canaries_source_ordinal_and_PBW_coefficients":tested,
                "global_invisible_graph_columns_by_explicit_section_identity":H_DIM,
                "traceful_derivative_metric_section_check":true,
                "scope":"The changed 903-coordinate ordinary comparison source, not the original frozen physical complex."
            });
            fs::write(path,serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
        }
    }

    #[test]
    fn global_ordinary_exact_appends_and_literal_tower() {
        let Some(plan) = checked_plan() else {
            return;
        };
        let trace = |m: &LocalColumn| {
            let mut tr = ExactQi::zero();
            let mut index = 0;
            for a in 0..V {
                if let Some(z) = m.get(&(index, constant_word())) {
                    tr.add_assign(&z.scaled(&r(lorentz_sign(a))));
                }
                index += V - a;
            }
            tr
        };
        let old = global_ordinary_column(&plan, H_DIM).unwrap();
        let legacy = plan.source_column(H_DIM).unwrap();
        assert_eq!(trace(&old.metric), ExactQi::from_integer(-22));
        assert_eq!(old.metric.len(), V);
        assert!(old.matter.threeform_potential.keys().all(|(_, w)| *w != constant_word()));
        assert!(old.matter.gravitino_potential.keys().all(|(_, w)| *w != constant_word()));
        assert_eq!(old.metric, legacy.metric);
        assert_eq!(old.matter.threeform_potential, legacy.matter.threeform_potential);
        assert_eq!(old.matter.gravitino_potential, legacy.matter.gravitino_potential);
        let old_f = legacy.curvatures().unwrap();
        assert_eq!(global_auxiliary_curl(&old.matter).unwrap(), old_f.matter.primitive_descendant);
        let mut counts = [0; 4];
        let mut added = Vec::with_capacity(GLOBAL_ORDINARY_SOURCE_DIM - OLD_SOURCE_DIM);
        for i in OLD_SOURCE_DIM..GLOBAL_ORDINARY_SOURCE_DIM {
            let col = global_ordinary_column(&plan, i).unwrap();
            let f = col.curvatures().unwrap();
            let aux = global_auxiliary_curl(&col.matter).unwrap();
            assert!(curl(&aux, 4, true).unwrap().is_empty());
            assert!(curl(&f.matter.fourform, 4, false).unwrap().is_empty());
            assert!(curl(&f.matter.rarita_curl, 2, true).unwrap().is_empty());
            let j = i - OLD_SOURCE_DIM;
            if j < EXTRA_METRIC_DIM {
                assert!(trace(&col.metric).is_zero());
                assert!(!f.riemann.is_empty() && aux.is_empty());
            } else if j < EXTRA_METRIC_DIM + INDEPENDENT_A3_DIM {
                assert_eq!(col.matter.threeform_potential, LocalColumn::from([
                    ((j - EXTRA_METRIC_DIM, constant_word()), ExactQi::one())
                ]));
                assert_eq!(f.matter.fourform.len(), 8);
                assert_eq!(aux.len(), 8*S);
                assert!(f.matter.rarita_curl.is_empty());
            } else {
                assert_eq!(col.matter.gravitino_potential, LocalColumn::from([
                    ((j - EXTRA_METRIC_DIM - INDEPENDENT_A3_DIM, constant_word()), ExactQi::one())
                ]));
                assert_eq!(f.matter.rarita_curl.len(), 10);
                assert!(!aux.is_empty() && f.matter.fourform.is_empty());
            }
            counts[0] += f.riemann.len();
            counts[1] += f.matter.fourform.len();
            counts[2] += f.matter.rarita_curl.len();
            counts[3] += aux.len();
            // Independently assemble the identity starting with the curvature
            // output, i.e. applying D to G4 and W^2 to the Rarita two-form.
            let mut required = LocalColumn::new();
            for ((row, m), x) in &f.matter.fourform {
                for d in 0..S {
                    let q = CanonicalSuperPolynomial { terms: BTreeMap::from([(m.clone(), x.clone())]) };
                    for (w, z) in left_multiply_d(d, &q).unwrap().terms {
                        put_form(&mut required, &w, charge_transport(&SpinForm::from([(row*S+d,z)]), -1));
                    }
                }
            }
            for (w,z) in grade_rows(&f.matter.rarita_curl) {
                put_form(&mut required, &w, scale(act::<true>(&act::<true>(&z,2),3), rr(1,4)));
            }
            assert_eq!(required, aux);
            added.push(col);
        }
        let mut variants = 0;
        for b in V..ORDINARY_GAUGE_DIM {
            let g = global_ordinary_gauge(b).unwrap();
            let mut p = TraceCompensatedColumn::default();
            for ((row, m), z) in g {
                assert_eq!(m.exterior_spinor_mask, 0);
                let col = &added[row - OLD_SOURCE_DIM].matter;
                for (readout, target) in [
                    (&col.threeform_potential, &mut p.threeform_potential),
                    (&col.gravitino_potential, &mut p.gravitino_potential),
                ] {
                    for ((j, w), x) in readout {
                        assert_eq!(*w, constant_word());
                        coefficient(target, *j, &m, z.multiply(x));
                        variants += 1;
                    }
                }
            }
            let expected = if b < V + 55 {
                let seed = LocalColumn::from([((b - V, constant_word()), ExactQi::one())]);
                assert!(p.gravitino_potential.is_empty());
                assert_eq!(p.threeform_potential, curl(&seed, 2, false).unwrap());
                9
            } else {
                let seed = LocalColumn::from([((b - V - 55, constant_word()), ExactQi::one())]);
                assert!(p.threeform_potential.is_empty());
                assert_eq!(p.gravitino_potential, curl(&seed, 0, true).unwrap());
                V
            };
            assert_eq!(p.threeform_potential.len() + p.gravitino_potential.len(), expected);
            let c = p.curvatures().unwrap();
            assert!(c.fourform.is_empty() && c.rarita_curl.is_empty());
            assert!(global_auxiliary_curl(&p).unwrap().is_empty());
        }
        for v in 0..V {
            let mut z = LocalColumn::new();
            for a in 0..V {
                if a == v {
                    continue;
                }
                let pair = form_layout(2).mask_to_index[(1 << a) | (1 << v)].unwrap();
                for ((row, mut m), x) in global_ordinary_gauge(V + pair).unwrap() {
                    m.momentum = m.momentum.multiply_variable(a).unwrap();
                    coefficient(&mut z, row, &m, x.scaled(&r(if a < v { 1 } else { -1 })));
                }
            }
            assert!(z.is_empty());
        }
        assert!(curl(&curl(&LocalColumn::from([((0, constant_word()), ExactQi::one())]),0,false).unwrap(),1,false).unwrap().is_empty());
        assert_eq!(variants, 55*9 + 32*V);
        if let Some(path) = std::env::var_os("ADYNKRA_FK_GLOBAL_ORDINARY_RECEIPT") {
            let payload = serde_json::json!({
                "schema":"11d-global-ordinary-native-exact-appends-v1",
                "plan_sha256":PLAN_SHA256,
                "old_source_dimension":OLD_SOURCE_DIM,
                "added_source_dimensions":[EXTRA_METRIC_DIM,INDEPENDENT_A3_DIM,V*S],
                "source_dimension":GLOBAL_ORDINARY_SOURCE_DIM,
                "source_parameter_dimension":ORDINARY_GAUGE_DIM,
                "old_scale_constant_metric_trace":-22,
                "added_literal_matter_gauge_coefficients":variants,
                "added_exact_F_coefficient_counts":[counts[0],counts[1],counts[2],counts[3]],
                "F_coefficient_count_block_order":["riemann","G4","rarita","auxiliary_total"],
                "new_columns_all_total_descendant_identities_exact":true,
                "new_matter_FK_and_two_stage_source_tower_compositions_zero":true,
                "old_scalar_total_curl_matches_existing_primitive_curl":true
            });
            fs::write(path, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
        }
    }

    #[test]
    fn strict_typed_a3_plan_replays_vector_source_gauge() {
        let Some(plan) = checked_plan() else {
            return;
        };
        let reps = [0b111, 0b11100].map(|x| form_layout(3).mask_to_index[x].unwrap());
        let mut metric_cells = 0;
        let mut gauge_cells = 0;
        for b in 0..V {
            let input = Input::xi_scaled(b);
            let from_ours = metric(&input).unwrap();
            let gradient: LocalColumn = target_gradient(TargetSector::Graviton, b)
                .into_iter()
                .map(|(k, v)| (k, v.scaled(&r(-11 * lorentz_sign(b)))))
                .collect();
            assert_eq!(from_ours, gradient);
            metric_cells += from_ours.len();
            let a = plan.threeform(&input, Some(&reps)).unwrap();
            assert!(
                a.is_empty(),
                "xi {b}: {} entries, first {:?}",
                a.len(),
                a.first_key_value()
            );
            // Replay the canonical free-frame columns, including the
            // reconstructed time component, against the raw dual input.
            let g = gauge_column(b).unwrap();
            let mut reconstructed = LocalColumn::new();
            for ((source, m), x) in &g {
                let basis = Input::basis(*source);
                for v in 0..V {
                    for h in &basis.dual_h[v] {
                        coefficient(&mut reconstructed, v * S + h.spin, m, x.scaled(&r(h.c)));
                    }
                }
            }
            let mut raw = LocalColumn::new();
            let mut cache = BTreeMap::new();
            for v in 0..V {
                for h in &input.dual_h[v] {
                    emit(
                        &mut raw,
                        &mut cache,
                        v * S + h.spin,
                        h.word,
                        [0, 0],
                        &ExactQi::from_integer(h.c).scaled(&rr(-lorentz_sign(b), 11)),
                    )
                    .unwrap();
                }
            }
            assert_eq!(raw, reconstructed);
            gauge_cells += raw.len();
        }
        if let Some(path) = std::env::var_os("ADYNKRA_FK_FULL_SOURCE_GAUGE_RECEIPT") {
            let payload = serde_json::json!({
                "schema":"11d-trace-compensated-combined-vector-gauge-v1",
                "plan_sha256":PLAN_SHA256,
                "canonical_source_K_frame_PBW_entries":gauge_cells,
                "metric_equals_literal_gradient_PBW_entries":metric_cells,
                "independent_A3_components_replayed":[[0,1,2],[2,3,4]],
                "all_11_vector_parameters_exact_A3_zero":true,
                "legacy_to_metric_scalar_num_den_i":[11,2],
                "ordinary_parameter_dimension":ORDINARY_GAUGE_DIM,
                "source_parameter_dimension":SOURCE_GAUGE_DIM
            });
            fs::write(path, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
        }
    }

    #[test]
    fn combined_source_emits_one_curvature_complex_with_explicit_primitives() {
        let Some(plan) = checked_plan() else {
            return;
        };
        let mut output = Vec::new();
        let mut all_metric_exact_cells = 0;
        if let Some(path) = std::env::var_os("ADYNKRA_FK_COMBINED_METRIC_FIXTURE") {
            let j: serde_json::Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
            let columns = j["typed_H_columns"].as_array().unwrap();
            assert_eq!(columns.len(), H_DIM);
            for (col, entries) in columns.iter().enumerate() {
                let mut expected = LocalColumn::new();
                for v in entries.as_array().unwrap() {
                    let d = v[0].as_u64().unwrap();
                    let row = v[1].as_u64().unwrap() as usize;
                    let q = |k: usize| v[2][k].as_i64().unwrap();
                    coefficient(
                        &mut expected,
                        row,
                        &OrderedSuperderivativeMonomial {
                            exterior_spinor_mask: 1 << d,
                            momentum: FormalMomentumMonomial::constant(),
                        },
                        ExactQi {
                            real: rr(q(0), q(1)),
                            imaginary: rr(q(2), q(3)),
                        },
                    );
                }
                assert_eq!(metric(&Input::basis(col)).unwrap(), expected);
                all_metric_exact_cells += expected.len();
            }
        }
        // Independent conformal part and the first independent spinor
        // two-form column, rather than two examples of the same type.
        for source in [H_DIM, H_DIM + 1] {
            let L = plan.source_column(source).unwrap();
            let F = L.curvatures().unwrap();
            assert_eq!(!F.riemann.is_empty(), source == H_DIM);
            assert!(!F.matter.fourform.is_empty() && !F.matter.rarita_curl.is_empty());
            assert!(!F.matter.primitive_descendant.is_empty());
            assert!(curl(&F.matter.fourform, 4, false).unwrap().is_empty());
            assert!(curl(&F.matter.rarita_curl, 2, true).unwrap().is_empty());
            assert!(
                curl(&F.matter.primitive_descendant, 4, true)
                    .unwrap()
                    .is_empty()
            );
            let mut lhs = LocalColumn::new();
            for ((row, m), x) in &F.matter.fourform {
                let poly = CanonicalSuperPolynomial {
                    terms: BTreeMap::from([(m.clone(), x.clone())]),
                };
                for d in 0..S {
                    for (w, z) in left_multiply_d(d, &poly).unwrap().terms {
                        put_form(
                            &mut lhs,
                            &w,
                            charge_transport(&SpinForm::from([(row * S + d, z)]), -1),
                        );
                    }
                }
            }
            let mut rhs = F.matter.primitive_descendant.clone();
            for (w, z) in grade_rows(&F.matter.rarita_curl) {
                put_form(
                    &mut rhs,
                    &w,
                    scale(act::<true>(&act::<true>(&z, 2), 3), rr(-1, 4)),
                );
            }
            assert_eq!(rhs, lhs);
            output.push([
                source,
                F.riemann.len(),
                F.matter.fourform.len(),
                F.matter.rarita_curl.len(),
                F.matter.primitive_descendant.len(),
                lhs.len(),
            ]);
            eprintln!("full source counts {:?}", output.last().unwrap());
        }
        if let Some(out) = std::env::var_os("ADYNKRA_FK_FULL_SOURCE_ASSEMBLY_RECEIPT") {
            let report = serde_json::json!({
                "schema":"11d-trace-compensated-full-PBW-source-assembly-v1",
                "plan_sha256":PLAN_SHA256,
                "source_dimension":SOURCE_DIM,
                "source_and_executable_F_rows":output,
                "row_layout":["source","riemann","G4","rarita","primitive","descendant"],
                "all_available_typed_metric_fixture_cells_matching":all_metric_exact_cells,
                "legacy_scalar_to_metric_scalar_num_den_i":[11,2],
                "exact_Bianchi_and_descendant_reconstruction":true,
                "scope":"Auxiliary-extended source, not a replacement of the frozen 320 source."
            });
            fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        }
    }

    #[test]
    fn combined_gauge_reduces_form_exact_parameters() {
        for v in 0..V {
            let mut joined = gauge_column(ORDINARY_GAUGE_DIM + v).unwrap();
            for a in 0..V {
                if a == v {
                    continue;
                }
                let pair = form_layout(2).mask_to_index[(1 << a) | (1 << v)].unwrap();
                let c = if a < v { 1 } else { -1 };
                for ((row, mut m), x) in gauge_column(V + pair).unwrap() {
                    m.momentum = m.momentum.multiply_variable(a).unwrap();
                    coefficient(&mut joined, row, &m, x.scaled(&r(c)));
                }
            }
            assert!(joined.is_empty());
        }
    }

    #[test]
    fn typed_frame_matter_operator_matches_independent_exterior_coefficients() {
        let Some(plan) = checked_plan() else {
            return;
        };
        let Some(path) = std::env::var_os("ADYNKRA_FK_INDEPENDENT_TYPED_A3_COEFFICIENTS") else {
            return;
        };
        let raw = fs::read(path).unwrap();
        let data: serde_json::Value = serde_json::from_slice(&raw).unwrap();
        let faces = lexicographic_combinations(3);
        let charge = real_charge();
        let mut checked = 0;
        for (i, trial) in data["data"].as_array().unwrap().iter().enumerate() {
            if ![0, 1, 2, 3].contains(&i) {
                continue;
            }
            let v = trial["free_spatial_H"][0].as_u64().unwrap() as usize;
            let dual = trial["free_spatial_H"][1].as_u64().unwrap() as usize;
            let s = (0..S).find(|&s| charge[dual][s] != 0).unwrap();
            let scale = r(i64::from(charge[dual][s]));
            let A = plan
                .threeform(&Input::basis((v - 1) * S + s), None)
                .unwrap();
            assert!(!A.is_empty());
            let mask = trial["descending_D4"]
                .as_array()
                .unwrap()
                .iter()
                .fold(0u32, |a, d| a | (1 << d.as_u64().unwrap()));
            let mut actual = SpinForm::new();
            for ((face, m), z) in A {
                if m.exterior_spinor_mask.count_ones() != 3
                    || m.exterior_spinor_mask & !mask != 0
                    || m.momentum.exponents.iter().any(|&x| x != 0)
                {
                    continue;
                }
                let d = (mask ^ m.exterior_spinor_mask).trailing_zeros() as usize;
                let pol = CanonicalSuperPolynomial {
                    terms: BTreeMap::from([(m, z.scaled(&scale))]),
                };
                for (w, x) in left_multiply_d(d, &pol).unwrap().terms {
                    if w.exterior_spinor_mask == mask {
                        add_sparse(&mut actual, face * S + d, x);
                    }
                }
            }
            let mut expected = SpinForm::new();
            for u in [
                &trial["raw_lower_DA_columns"][0],
                &trial["fourth_raw_lower_DA_column"],
            ] {
                for v in u.as_array().unwrap() {
                    let idx = v[0].as_u64().unwrap() as usize;
                    let m = faces[idx / S].iter().fold(0usize, |x, a| x | (1 << a));
                    let face = form_layout(3).mask_to_index[m].unwrap();
                    add_sparse(
                        &mut expected,
                        face * S + idx % S,
                        ExactQi::from_integer(v[1].as_i64().unwrap()),
                    );
                }
            }
            assert_eq!(actual, expected, "fixture source sample {i}");
            checked += actual.len();
        }
        assert!(checked > 0);
        if let Some(path) = std::env::var_os("ADYNKRA_FK_TYPED_A3_H_REPLAY_RECEIPT") {
            let report = serde_json::json!({
                "schema":"11d-combined-native-H-A3-exterior-crosscheck-v1",
                "plan_sha256":PLAN_SHA256,
                "independent_input_sha256":format!("{:x}",Sha256::digest(&raw)),
                "source_samples":[0,1,2,3],"nonzero_exact_D4_coefficients":checked
            });
            fs::write(path, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        }
    }
}
