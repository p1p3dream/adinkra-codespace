// Integral rank of the compressed non-null block. Independent cyclic
// signed coordinate changes and direct lookup from a cubic input.
use std::collections::BTreeMap as M;
type K = [u8; 5];
type R = M<usize, i128>;
fn sg(x: u8) -> i128 {
    if x.count_ones() & 1 == 0 {
        1
    } else {
        -1
    }
}
fn pair(i: u8) -> i128 {
    -2 * sg(i & 10)
}
fn gr(i: u8) -> i32 {
    (i & 15).count_ones() as i32 - 2
}
fn op(m: u8, i: u8) -> (u8, i128) {
    let k = if i < 16 { i } else { 31 - i };
    let j = [3, 5, 6, 9, 10, 12].iter().position(|&r| r == k).unwrap();
    let b = 1 << j;
    if (i < 16) != (m & b != 0) {
        return (m, 0);
    }
    (m ^ b, sg(m & (b - 1)) * if i < 16 { 1 } else { pair(i) })
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn put(b: &mut [R], mut r: R) {
    r.retain(|_, v| *v != 0);
    while let Some((&k, &x)) = r.first_key_value() {
        let t = &b[k];
        if t.is_empty() {
            b[k] = r;
            return;
        }
        let u = t[&k];
        for a in r.values_mut() {
            *a *= u
        }
        for (l, a) in t {
            *r.entry(*l).or_default() -= a * x
        }
        r.retain(|_, v| *v != 0);
        let d = r.values().fold(0, |g, &a| gcd(g, a));
        if d > 1 {
            for a in r.values_mut() {
                *a /= d
            }
        }
    }
}
fn main() {
    let mut tables = vec![M::<K, i128>::new(); 8];
    for ln in include_str!("function3520.tsv").lines() {
        let u: Vec<_> = ln
            .split_whitespace()
            .map(|s| s.parse::<i128>().unwrap())
            .collect();
        for h in 0..8 {
            let mut f = u[5];
            let mut k = [0; 5];
            for j in 0..5 {
                let mut x = u[j] as u8;
                for _ in 0..h % 4 {
                    if x & 8 != 0 {
                        f *= sg(x & 7)
                    }
                    x = (x & 16) | ((x << 1) & 14) | ((x >> 3) & 1);
                }
                if h >= 4 {
                    f *= sg(x & 16);
                    x ^= 16;
                }
                k[j] = x;
            }
            k[1..].sort_unstable();
            assert!(tables[h].insert(k, f).is_none());
        }
    }
    let mut b = vec![R::new(); 512];
    let mut count = 0;
    for grade in [6, 5] {
        for l in 0..32 {
            for m in l..32 {
                for n in m..32 {
                    if gr(l) + gr(m) + gr(n) != grade {
                        continue;
                    }
                    for neg in 0..=32u8 {
                        if (grade == 6 && (neg == 32 || gr(neg) != -1)) || (grade == 5 && neg != 32)
                        {
                            continue;
                        }
                        let mut support = vec![];
                        for i in 0..32 {
                            for j in 0..32 {
                                if gr(i) + gr(j) != 5 - grade {
                                    continue;
                                }
                                if grade == 6
                                    && !((i == neg && gr(j) == 0) || (j == neg && gr(i) == 0))
                                {
                                    continue;
                                }
                                if grade == 5 && gr(i) != 0 && !(gr(i) < 0 && i + j == 31) {
                                    continue;
                                }
                                let mut k = [i, j, l, m, n];
                                k[1..].sort_unstable();
                                for (h, t) in tables.iter().enumerate() {
                                    if let Some(&x) = t.get(&k) {
                                        support.push((i, j, h, x));
                                    }
                                }
                            }
                        }
                        for a in 0..64 {
                            let mut r = R::new();
                            for &(i, j, h, x) in &support {
                                let (z, y) = if grade == 6 {
                                    if j == neg {
                                        op(a, i)
                                    } else {
                                        let (z, f) = op(a, j);
                                        (z, -f)
                                    }
                                } else if gr(i) < 0 {
                                    (a, pair(i))
                                } else {
                                    let (d, f) = op(a, j);
                                    let (e, g) = op(d, i);
                                    (e, f * g)
                                };
                                *r.entry(h * 64 + z as usize).or_default() += x * y;
                            }
                            put(&mut b, r);
                            count += 1;
                        }
                    }
                }
            }
        }
        let r = b.iter().filter(|x| !x.is_empty()).count();
        println!(
            "through grade {grade}: {count} columns; exact rank {r}, regular {}",
            64 * r
        );
    }
    assert_eq!(b.iter().filter(|r| !r.is_empty()).count(), 436);
}
