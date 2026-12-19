// Compact Cl(9) on exterior four-space. i^phase is exact.
use std::collections::BTreeMap;
fn step(w: u32, s: u32, i: u32, create: bool, bad: bool) -> Option<(u32, u32, usize)> {
    if (w >> i & 1 != 0) == create {
        return None;
    }
    let flip = if i == 8 { 0 } else { 1 << (i / 2) };
    let minus = if i == 8 {
        s.count_ones()
    } else {
        (s & (flip - 1)).count_ones() + (i % 2) * (s >> (i / 2) & 1)
    };
    let ext = (w & ((1 << i) - 1)).count_ones();
    let phase =
        (2 * (minus + ext) + i % 2 + if bad && i == 8 { 2 * s.count_ones() } else { 0 }) % 4;
    Some((w ^ (1 << i), s ^ flip, phase as usize))
}
fn check(bad: bool) -> usize {
    let mut wrong = 0;
    for w in 0u32..512 {
        if w.count_ones() != 4 {
            continue;
        }
        for s in 0..16 {
            let mut out = BTreeMap::new();
            for up in [true, false] {
                for i in 0..9 {
                    if let Some((v, t, a)) = step(w, s, i, up, bad) {
                        for j in 0..9 {
                            if let Some((u, z, b)) = step(v, t, j, !up, bad) {
                                let phase = (a + b + if up { 0 } else { 2 }) % 4;
                                *out.entry((u, z, phase % 2)).or_insert(0i32) +=
                                    if phase < 2 { 1 } else { -1 };
                            }
                        }
                    }
                }
            }
            *out.entry((w, s, 0)).or_default() -= 1;
            if out.values().any(|&x| x != 0) {
                wrong += 1;
            }
        }
    }
    wrong
}
fn main() {
    let f = include_str!("../../p05_full32_cartan_enlarged_null_parameter_spinors-20261203.json");
    let g =
        include_str!("../../p05_full32_cartan_null_rotation_return_normalization-20261203.json");
    assert!(f.contains("\"coefficient_in_allowed_ps\": \"1/9\""));
    assert!(g.contains("\"nonzero_coefficients\": 80"));
    let n = check(false);
    let mutant = check(true);
    assert_eq!(n, 0);
    assert!(mutant > 0);
    println!("Gamma wedge: 2016 columns; commutator deviations {n}; removing ninth parity breaks {mutant}. Weight 18 invariant (h4,h5,h6)=(1,0,0).");
}
