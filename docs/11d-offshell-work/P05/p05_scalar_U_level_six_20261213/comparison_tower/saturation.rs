// Cartan first strand at internal degree 5. B5, doubled coordinates, adapted
// from the highest-coefficient test in cartan-block.rs.
use std::collections::BTreeMap;
const P: i64 = 65521;
type V = [i32; 5];
type Row = BTreeMap<usize, i64>;
fn reduce(mut rows: Vec<Row>) -> usize {
    rows.sort_by_key(|r| r.len());
    let mut e = BTreeMap::<usize, Row>::new();
    for mut r in rows {
        while let Some((&i, &a)) = r.first_key_value() {
            if let Some(b) = e.get(&i) {
                for (&k, &x) in b {
                    let v = (r.get(&k).copied().unwrap_or(0) - a * x).rem_euclid(P);
                    if v == 0 {
                        r.remove(&k);
                    } else {
                        r.insert(k, v);
                    }
                }
            } else {
                let (mut n, mut x, mut inv) = (P - 2, a, 1);
                while n > 0 {
                    if n & 1 != 0 {
                        inv = inv * x % P
                    }
                    x = x * x % P;
                    n /= 2
                }
                assert_eq!(a * inv % P, 1);
                for c in r.values_mut() {
                    *c = *c * inv % P
                }
                e.insert(i, r);
                break;
            }
        }
    }
    e.len()
}
fn spin_dim(mu: V) -> i128 {
    let mut a = 1i128;
    let mut b = 1i128;
    let rho = [9, 7, 5, 3, 1];
    for i in 0..5 {
        let x = rho[i] + mu[i];
        a *= i128::from(x);
        b *= i128::from(rho[i]);
        for j in 0..i {
            a *= i128::from((rho[j] + mu[j]).pow(2) - x * x);
            b *= i128::from(rho[j] * rho[j] - rho[i] * rho[i]);
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn kernel(remove_top: bool) -> i128 {
    let mut groups = BTreeMap::<V, Vec<u32>>::new();
    for a in 0..32 {
        for b in 0..a {
            for c in 0..b {
                for d in 0..c {
                    let mu = std::array::from_fn(|j| {
                        1 + [a, b, c, d]
                            .iter()
                            .map(|s| if s & (16 >> j) != 0 { 1 } else { -1 })
                            .sum::<i32>()
                    });
                    if mu[4] >= 0 && mu.windows(2).all(|ab| ab[0] >= ab[1]) {
                        groups
                            .entry(mu)
                            .or_default()
                            .push((1 << a) | (1 << b) | (1 << c) | (1 << d));
                    }
                }
            }
        }
    }
    assert_eq!(groups.len(), 16);
    let mut total = 0;
    for (mu, masks) in groups {
        let mut rows = BTreeMap::<(usize, u32), Row>::new();
        for (col, &m) in masks.iter().enumerate() {
            if remove_top && m >> 31 != 0 {
                rows.entry((5, m)).or_default().insert(col, 1);
            }
            for i in 0..5 {
                let mut stage = BTreeMap::from([(m, 1i64)]);
                for _ in 0..if i == 4 { 2 } else { 1 } {
                    let mut next = BTreeMap::new();
                    for (v, coeff) in stage {
                        for s in 0..32 {
                            if v >> s & 1 == 0 {
                                continue;
                            }
                            let bit = 16 >> i;
                            if s & (bit | bit >> 1) != bit >> 1 {
                                continue;
                            }
                            let t = s + bit - (bit >> 1);
                            if v >> t & 1 != 0 {
                                continue;
                            }
                            let between = v & ((1u32 << t) - (2u32 << s));
                            let sign = if between.count_ones() % 2 == 0 { 1 } else { -1 };
                            *next.entry(v ^ (1 << s) ^ (1 << t)).or_default() += coeff * sign;
                        }
                    }
                    stage = next;
                }
                for (v, c) in stage {
                    if c != 0 {
                        rows.entry((i, v)).or_default().insert(col, c.rem_euclid(P));
                    }
                }
            }
        }
        let n = masks.len() - reduce(rows.into_values().collect());
        total += n as i128 * spin_dim(mu);
        if remove_top {
            println!(
                "B5 {mu:?} masks={} kernel_cap={n} dim={}",
                masks.len(),
                spin_dim(mu)
            );
        }
    }
    total
}
fn main() {
    let k = kernel(true);
    assert_eq!(k, 201376);
    assert!(kernel(false) > k);
    println!("B5 degree 5: kernel <= {k} = exterior(32,5); missing deletion rejected");
    let h = [1i64, 16, 70, 112, 70, 16, 1];
    let mut poly = [0i64; 23];
    poly[..7].copy_from_slice(&h);
    for _ in 0..16 {
        for i in (1..23).rev() {
            poly[i] -= poly[i - 1];
        }
    }
    let e: Vec<_> = poly
        .iter()
        .enumerate()
        .map(|(i, &n)| if i % 2 == 0 { n } else { -n })
        .collect();
    assert!(e.iter().eq(e.iter().rev()));
    let r: i64 = e[..9].iter().sum();
    let f = [-e[2], -e[3], -e[4]];
    assert_eq!(f, [66, 352, 462]);
    let cost: i64 = f
        .iter()
        .enumerate()
        .map(|(i, n)| n * ((16 - 2 - i as i64) / 2))
        .sum();
    let light = (9 + 1) * 2 + 16 + 16 + 36;
    let lost = r - 2 * 256 * light - cost + 1;
    println!(
        "Euler {:?}; rank2 >= {r}; rank1={}; order1 <= {}; null length={}; target order >= {lost}",
        &e[..9],
        f.iter().sum::<i64>() - 1,
        cost - 1,
        256 * light
    );
    assert_eq!(lost, 4039);
}
