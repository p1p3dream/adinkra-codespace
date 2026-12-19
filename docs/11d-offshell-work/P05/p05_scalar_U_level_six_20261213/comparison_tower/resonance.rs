use std::collections::{BTreeMap as M, BTreeSet as S};
type K = [u8; 5];
type R = M<K, i64>;
fn next(r: &R) -> R {
    let mut z = R::new();
    for (&k, &n) in r {
        for i in 0..5 {
            if k[i] & 16 == 0 || i > 1 && k[i] == k[i - 1] {
                continue;
            }
            let mut y = k;
            y[i] ^= 16;
            let mult = if i == 0 {
                1
            } else {
                y[1..].iter().filter(|&&c| c == y[i]).count() as i64
            };
            y[1..].sort();
            *z.entry(y).or_default() += n * mult;
        }
    }
    z.retain(|_, a| *a != 0);
    z
}
fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn main() {
    let mut tab = [[[0i64; 2]; 7]; 4];
    for idx in 0..2 {
        let mut r = R::new();
        for line in std::fs::read_to_string(format!("row4224_{idx}.tsv"))
            .unwrap()
            .lines()
        {
            let u = line
                .split_whitespace()
                .map(|v| v.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            r.insert(std::array::from_fn(|i| u[i] as u8), u[5]);
        }
        for h in 0..4 {
            for j in 0..4 {
                let mut pairs = M::<(u8, u8), i64>::new();
                for (&k, &v) in &r {
                    for b in 1..5 {
                        if b > 1 && k[b] == k[b - 1] {
                            continue;
                        }
                        let c = (1..5).filter(|&l| l != b).map(|l| k[l]).collect::<Vec<_>>();
                        if c.iter().any(|&x| x != 31 && x != 15)
                            || c.iter().filter(|&&x| x == 15).count() != j
                        {
                            continue;
                        }
                        let (a, b) = (k[0], k[b]);
                        assert_eq!((a ^ b) & 15, 15);
                        *pairs.entry((a, b)).or_default() += v;
                    }
                }
                for (&(a, b), &v) in &pairs {
                    if a ^ b != 31 {
                        if (a & 15).count_ones() == 2 {
                            assert_eq!(v, pairs[&(b, a)]);
                        }
                        assert_ne!(h, j)
                    } else {
                        assert_eq!(h, j)
                    }
                }
                if j != h {
                    continue;
                }
                for bits in 0u32..64 {
                    let mut total = 0;
                    for (&(a, b), &v) in &pairs {
                        assert_eq!(a ^ b, 31);
                        let g = (a & 15).count_ones() as i32 - 2;
                        let on = if g != 0 {
                            g < 0
                        } else {
                            let site = [3, 5, 6, 9, 10, 12]
                                .iter()
                                .position(|&k| k == a.min(b))
                                .unwrap();
                            (a < 16) == (bits >> site & 1 == 1)
                        };
                        if on {
                            total += v
                                * (if (a & 10).count_ones() % 2 == 0 {
                                    -2
                                } else {
                                    2
                                })
                        }
                    }
                    let scale = [1, 1, 2, 6][j];
                    assert_eq!(total % scale, 0);
                    let t = &mut tab[j][bits.count_ones() as usize][idx];
                    if bits & (bits + 1) != 0 {
                        assert_eq!(*t, total / scale)
                    }
                    *t = total / scale;
                }
            }
            r = next(&r)
        }
        assert!(r.is_empty());
    }
    let mut lines = S::new();
    for (j, row) in tab.iter().enumerate() {
        println!("j={j} {row:?}");
        for &[a, b] in row {
            let d = gcd(a, b);
            assert_ne!(d, 0);
            let s = if b < 0 || b == 0 && a > 0 { -1 } else { 1 };
            lines.insert((b / d * s, -a / d * s));
        }
    }
    for &(x, y) in &lines {
        let mut zeros = vec![];
        for (j, row) in tab.iter().enumerate() {
            for (n, &[a, b]) in row.iter().enumerate() {
                if x * a + y * b == 0 {
                    zeros.push((j, n));
                }
            }
        }
        assert!(tab.iter().any(|r| x * r[6][0] + y * r[6][1] != 0));
        println!("{x}:{y} => {zeros:?}");
    }
    println!("{} singular lines", lines.len());
}
