use std::{collections::BTreeMap, env, fs};
type Z = [i32; 3];
type V = BTreeMap<u32, Z>;
type Form = [[Z; 32]; 32];
fn add(v: &mut V, m: u32, z: Z) {
    let x = v.entry(m).or_default();
    for i in 0..3 {
        x[i] += z[i]
    }
    if *x == [0; 3] {
        v.remove(&m);
    }
}
fn times(a: Z, b: Z) -> Z {
    let mut z = [0; 3];
    for i in 0..3 {
        for j in 0..3 {
            if i + j < 3 {
                z[i + j] += a[i] * b[j]
            } else {
                assert_eq!(a[i] * b[j], 0)
            }
        }
    }
    z
}
fn sig(n: u32) -> i32 {
    1 - 2 * (n.count_ones() % 2) as i32
}
fn above(m: u32, i: usize) -> u32 {
    m & (!0u32).checked_shl((i + 1) as u32).unwrap_or(0)
}
fn right(v: &V, i: usize, c: &Form, mutation: bool) -> V {
    let mut out = V::new();
    for (&m, &a) in v {
        if m >> i & 1 == 0 {
            add(&mut out, m | (1 << i), times(a, [sig(above(m, i)), 0, 0]));
        }
        for j in i + 1..32 {
            if m >> j & 1 != 0 && c[i][j] != [0; 3] {
                let phase = sig(above(m, j)) * if mutation && i == 0 && j == 15 { -1 } else { 1 };
                add(
                    &mut out,
                    m ^ (1 << j),
                    times(a, times(c[i][j], [phase, 0, 0])),
                );
            }
        }
    }
    out
}
fn residual(i: usize, j: usize, m: u32, c: &Form, mutation: bool) -> V {
    let v = V::from([(m, [1, 0, 0])]);
    let mut a = right(&right(&v, j, c, mutation), i, c, mutation);
    for (k, x) in right(&right(&v, i, c, mutation), j, c, mutation) {
        add(&mut a, k, x)
    }
    add(&mut a, m, times([-1, 0, 0], c[i][j]));
    a
}
fn main() {
    let p = env::args().nth(1).unwrap();
    let b = fs::read(p).unwrap();
    assert_eq!(&b[..8], b"SQPGATE1");
    // Archived C Γ bilinear in the trait frame k-2δℓ after the normal coordinate
    // and charge convention used by the pinned bracket receipt.
    let raw = |a: usize, i: usize, j: usize| {
        let z = 72 + 2 * (1024 * a + 32 * (31 - i) + j);
        2 * i32::from(i16::from_le_bytes(b[z..z + 2].try_into().unwrap())) * sig((i as u32) & 21)
    };
    let mut c = [[[0; 3]; 32]; 32];
    let mut h = [0; 16];
    for i in 0..16 {
        h[i] = raw(6, i, 15 - i) / 2;
        assert!(h[i].abs() == 1);
    }
    for i in 0..32 {
        for j in 0..32 {
            let a = if i >= 16 && i + j == 47 {
                -2 * h[i - 16]
            } else {
                0
            };
            let d = if i < 16 && i + j == 15 { 2 * h[i] } else { 0 };
            assert_eq!((raw(1, i, j), raw(6, i, j)), (a, d));
            c[i][j] = [a, d, 0];
        }
    }
    let mut checks = [0; 3];
    let mut masks = 0;
    for i in 0..32 {
        for j in i..32 {
            let partner = |i: usize| if i < 16 { 15 - i } else { 47 - i };
            let mut points = vec![i, j, partner(i), partner(j)];
            points.sort();
            points.dedup();
            let mut reps = points.clone();
            let mut start = 0;
            for &stop in &points {
                if start < stop {
                    reps.push(start)
                }
                start = stop + 1;
            }
            if start < 32 {
                reps.push(start)
            }
            for bits in 0..(1u32 << reps.len()) {
                let m = reps
                    .iter()
                    .enumerate()
                    .fold(0, |v, (k, &x)| v | (((bits >> k) & 1) << x));
                assert!(residual(i, j, m, &c, false).is_empty(), "{i} {j} {m}");
                masks += 1;
            }
            checks[if j < 16 {
                0
            } else if i < 16 {
                1
            } else {
                2
            }] += 1;
        }
    }
    assert_eq!(checks, [136, 256, 136]);
    let mutate = residual(0, 15, 0, &c, true);
    assert_eq!(mutate, V::from([(0, [0, -4, 0])]));
    println!("metric_h={h:?}\nradical_mixed_active_pairs={checks:?}\nspectator_parity_cases={masks}\nresiduals=0\nmutated_pair_0_15_empty={mutate:?}");
}
