//! Common exact integer lift of the primal leading hook. Each admissible
//! unordered pair is scheduled once, in ascending insertion order.

use std::collections::BTreeMap;

use super::super::p3_weyl_hook_response::{
    CUBIC_PLAN_DENOMINATOR, CUBIC_PLAN_PAIRS, CubicPlanEntry, CubicSketchPlan,
};
use super::super::{GAUGE_DEGREE_COUNT, GaussianResidue, ModularFxStaticData};

pub(super) fn build_quadratic_plan(data: &ModularFxStaticData) -> Result<CubicSketchPlan, String> {
    let p = data.prime;
    let mut hooks = BTreeMap::<(usize, u8, u16), GaussianResidue>::new();
    for target in &data.target {
        let slot = usize::from(target.vector_weight) * 32 + usize::from(target.spinor_weight);
        for template in &data.templates
            [data.template_offsets[slot] as usize..data.template_offsets[slot + 1] as usize]
        {
            let v = hooks
                .entry((
                    usize::from(template.derivative_spinor),
                    template.sector,
                    template.output_coordinate,
                ))
                .or_default();
            *v = v.add(template.coefficient.scale(target.coefficient, p), p);
        }
    }
    hooks.retain(|_, value| !value.is_zero());
    let mut entries = Vec::new();
    let mut offsets = Vec::with_capacity(GAUGE_DEGREE_COUNT * 32 * CUBIC_PLAN_PAIRS + 1);
    let lift = |x: u32| {
        let raw = u64::from(x) * u64::from(CUBIC_PLAN_DENOMINATOR) % u64::from(p);
        let signed = raw as i64
            - if raw > u64::from(p / 2) {
                i64::from(p)
            } else {
                0
            };
        i16::try_from(signed).map_err(|_| "leading common coefficient exceeds i16")
    };
    for gauges in &data.gauge_by_degree_and_free_spinor {
        let mut slice = BTreeMap::<(usize, u8, u16), GaussianResidue>::new();
        for gauge in gauges {
            let g = usize::from(gauge.derivative_spinor);
            for (&(f, sector, coord), &value) in &hooks {
                if g == f {
                    continue;
                }
                let mut value = gauge.coefficient.multiply(value, p);
                if g > f {
                    value = value.negate(p);
                }
                let key = (g.min(f) * 32 + g.max(f), sector, coord);
                let v = slice.entry(key).or_default();
                *v = v.add(value, p);
            }
        }
        let mut cursor = slice.into_iter().peekable();
        for pair in 0..CUBIC_PLAN_PAIRS {
            offsets
                .push(u32::try_from(entries.len()).map_err(|_| "leading hook plan exceeds u32")?);
            while cursor.peek().is_some_and(|((i, _, _), _)| *i == pair) {
                let ((_, sector, coordinate), v) = cursor.next().unwrap();
                if !v.is_zero() {
                    entries.push(CubicPlanEntry {
                        real: lift(v.real)?,
                        imaginary: lift(v.imaginary)?,
                        coordinate,
                        axis: 0,
                        sector,
                    });
                }
            }
        }
        if cursor.next().is_some() {
            return Err("unpartitioned leading plan".into());
        }
    }
    if entries.is_empty() {
        return Err("empty leading plan".into());
    }
    offsets.push(u32::try_from(entries.len()).map_err(|_| "leading hook plan exceeds u32")?);
    Ok(CubicSketchPlan { offsets, entries })
}
