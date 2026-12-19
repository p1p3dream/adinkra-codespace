// Finite direct-visibility filter; see M5-PAIR-TOP. Ordinary SU(2) labels.
use std::collections::{BTreeMap as Map, BTreeSet as Set};
type V = [i32; 2];
type Char = Map<V, i64>;
fn shift(f: &Char, g: &mut Char, [a, b]: V, c: i64) {
    for (&[x, y], &n) in f {
        if n != 0 {
            *g.entry([x + a, y + b]).or_default() += c * n
        }
    }
}
fn delta(f: &Char, [x, y]: V) -> Char {
    let mut g = Char::new();
    shift(f, &mut g, [0, 0], 2);
    shift(f, &mut g, [x, y], -1);
    shift(f, &mut g, [-x, -y], -1);
    g.retain(|_, v| *v != 0);
    g
}
fn at(g: &Char, k: V) -> i64 {
    *g.get(&k).unwrap_or(&0)
}
fn main() {
    for (l, w) in [
        (53, [[1i32, 1], [-1, 1], [0, -2], [-1, 2], [-1, -2]]),
        (55, [[1, 3], [0, -2], [1, -3], [-2, 2], [-2, -2]]),
    ] {
        let mut norms = Set::new();
        for [a, b] in w {
            for [c, d] in w {
                for s in [-1, 1] {
                    let det = (a * d - b * c).abs();
                    if det > 0 {
                        let x = (d - s * b).abs();
                        let y = (a * s - c).abs();
                        assert!(if l == 53 {
                            x <= 3 * det && y <= 2 * det
                        } else {
                            (2 * x <= 5 * det && 2 * y <= det)
                                || (4 * x <= 5 * det && 4 * y <= 3 * det)
                        });
                        norms.insert([x, y, det]);
                    }
                }
            }
        }
        println!("L{l} absolute pair slopes [h,z,divisor] {norms:?}");
        let mut labels = Char::new();
        for i in 0..32 {
            let v = std::array::from_fn(|j| {
                let t: i32 = (0..5).map(|k| w[k][j] * (1 - 2 * ((i >> k) & 1))).sum();
                assert_eq!(t % 2, 0);
                t / 2
            });
            *labels.entry(v).or_default() += 1;
        }
        let mut groups = vec![];
        let mut neutral = 0;
        for (&[x, y], &n) in &labels {
            if x < 0 || y < 0 {
                continue;
            }
            let mut m = n - at(&labels, [x + 2, y]);
            assert!(m >= 0);
            if x + y == 0 {
                neutral = m;
                continue;
            }
            if y == 0 {
                assert_eq!(x % 2, 1);
                assert_eq!(m % 2, 0);
                m /= 2
            }
            for _ in 0..m {
                groups.push([x, y])
            }
        }
        assert_eq!(neutral, 2);
        assert_eq!(groups.iter().map(|[h, _]| h + 1).sum::<i32>(), 15);
        let hb: i32 = w.iter().map(|a| a[0].abs()).sum();
        let zb: i32 = w.iter().map(|a| a[1].abs()).sum();
        let boxsize = if l == 53 { 1 } else { 2 };
        println!("active choices {groups:?} and 0..2 neutral");
        let unit = Char::from([([0, 0], 1)]);
        let base = w.iter().fold(unit.clone(), |f, &v| delta(&f, v));
        let mut harmonics = vec![base; 25];
        for i in 2..harmonics.len() {
            harmonics[i].clear()
        }
        for [a, b] in w {
            for u in [[a, b], [-a, -b]] {
                for j in 1..harmonics.len() {
                    let (prev, rest) = harmonics.split_at_mut(j);
                    shift(&prev[j - 1], &mut rest[0], u, 1)
                }
            }
        }
        let mut reps = Set::new();
        let mut all = 0;
        let mut survivors = 0;
        let mut cut = [0; 25];
        for mask in 0..1 << groups.len() {
            let mut ext = [unit.clone(), Char::new()];
            for (i, &[x, y]) in groups.iter().enumerate() {
                if mask >> i & 1 == 0 {
                    continue;
                }
                for k in 0..=x {
                    let [mut e, mut o] = ext.clone();
                    shift(&ext[0], &mut o, [x - 2 * k, y], 1);
                    shift(&ext[1], &mut e, [x - 2 * k, y], 1);
                    ext = [e, o];
                }
            }
            let mut both = ext[0].clone();
            shift(&ext[1], &mut both, [0, 0], 1);
            for f in [&ext[0], &ext[1], &both] {
                if f.is_empty() || !reps.insert(f.clone()) {
                    continue;
                }
                let mh = f.keys().map(|k| k[0]).max().unwrap();
                let lo = f.keys().map(|k| k[1]).min().unwrap();
                let hi = f.keys().map(|k| k[1]).max().unwrap();
                let mut tries = vec![];
                for j in (6..=mh + boxsize * hb).step_by(7) {
                    for y in lo - boxsize * zb..=hi + boxsize * zb {
                        if l == 55 && f.keys().any(|k| (k[0] + k[1] + j - y) % 2 != 0) {
                            continue;
                        }
                        let v = at(f, [j, y]) - at(f, [j + 2, y]);
                        assert!(v >= 0);
                        tries.push((j, y, 2 * v));
                    }
                }
                all += tries.len();
                for (i, g) in harmonics.iter().enumerate() {
                    if tries.is_empty() {
                        break;
                    }
                    tries.retain_mut(|(j, y, rem)| {
                        let mut p = 0;
                        for (&[u, v], &m) in f {
                            p += m * (at(g, [*j - u, *y - v]) - at(g, [*j + 2 - u, *y - v]))
                        }
                        if p < 0 || p > *rem {
                            cut[i] += 1;
                            false
                        } else {
                            *rem -= p;
                            true
                        }
                    });
                }
                if !tries.is_empty() {
                    println!(
                        "left size {} mask {mask} trials {tries:?}",
                        f.values().sum::<i64>()
                    );
                    survivors += tries.len();
                }
            }
        }
        println!(
            "L{l} unique {} cases {all} first_fail {cut:?} left {survivors}",
            reps.len()
        );
    }
}
