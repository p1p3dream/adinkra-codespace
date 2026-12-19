// Ordinary three-form origin gauge and field-strength symbols along a non-null line.
// Compare sorted form coordinates with wedge/contract bit signs.
use std::collections::BTreeSet;
fn sign(m: u32, p: u32) -> i32 {
    (-1i32).pow((m & ((1 << p) - 1)).count_ones())
}
fn mask(v: &[u32]) -> u32 {
    v.iter().fold(0, |a, &k| a | (1 << k))
}
fn main() {
    let source = include_str!("../../p05_117_origin_ordinary_comparator_20261209/src/main.rs");
    assert!(source.contains("if x < p && p < y { -1 } else { 1 }"));
    for p in 0..11 {
        let mut im = BTreeSet::new();
        let mut signs = [0; 2];
        for x in 0..11 {
            for y in x + 1..11 {
                if p == x || p == y {
                    continue;
                }
                let s = if x < p && p < y { -1 } else { 1 };
                let v = mask(&[p, x, y]);
                assert_eq!(s, sign(v, p));
                assert!(im.insert(v));
                signs[usize::from(s < 0)] += 1;
            }
        }
        let mut transverse = BTreeSet::new();
        for z in (0u32..2048).filter(|x| x.count_ones() == 3) {
            if z & (1 << p) == 0 {
                assert!(!im.contains(&z));
                let w = z | (1 << p);
                assert!(transverse.insert(w));
                let mut t = vec![p];
                t.extend((0..11).filter(|i| z & (1 << i) != 0));
                let parity = t[1..].iter().filter(|&&x| x < p).count() as u32;
                assert_eq!(sign(z, p), (-1i32).pow(parity));
                assert_eq!((w ^ (1 << p), sign(z, p) * sign(w, p)), (z, 1));
            } else {
                assert!(im.contains(&z));
            }
        }
        assert_eq!((im.len(), transverse.len()), (45, 120));
        assert_eq!(signs[1], (p * (10 - p)) as usize);
        println!("axis {p}: incoming +/- {signs:?}, transverse 120, sum 165");
    }
    // Independent signed inverse using B5/D5 short roots at the two-form row.
    let mut counts = [0; 2];
    let mut pass = vec![];
    for s in 0..=2 {
        for v in 0..=1 {
            for h in 0..=1 {
                for a in 0..=1 {
                    for b in 0..=1 {
                        for f in 0..=2 {
                            for g in 0..=1 {
                                let mut value = 0;
                                for m in 0u32..32 {
                                    let w: [i32; 5] = std::array::from_fn(|j| {
                                        2 * i32::from(j < 2) + 2 * ((m >> j) & 1) as i32
                                    });
                                    value += (-1i32).pow(m.count_ones())
                                        * match w {
                                            [2, 2, 0, 0, 0] => a,
                                            [2, 2, 2, 0, 0] => b,
                                            _ => 0,
                                        };
                                }
                                let loss =
                                    s + 10 * v + 54 * h + 45 * a + 120 * b + 32 * f + 288 * g;
                                assert_eq!(value, a - b);
                                counts[usize::from(value == 0)] += 1;
                                if value == 0 && loss == 88 {
                                    pass.push([s, v, h, a, b, f, g]);
                                }
                                if value == 0 && a == 1 {
                                    assert!(loss >= 165);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(counts, [144, 144]);
    assert_eq!(pass, [[2, 0, 1, 0, 0, 1, 0]]);
    println!(
        "rejected/retained {counts:?}; loss 88 only {pass:?}; ordinary [1,1,0,1,0,1,0] rejected"
    );
}
