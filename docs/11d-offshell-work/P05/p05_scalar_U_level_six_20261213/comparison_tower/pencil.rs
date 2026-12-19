// Spin(10) half-spin exterior highest lines and the five lowest probes.
use std::collections::BTreeSet;
fn dim(w: [i64; 5]) -> i128 {
    let r = [8i128, 6, 4, 2, 0];
    let mut u = 1i128;
    let mut d = 1i128;
    for i in 0..5 {
        for j in i + 1..5 {
            u *= (w[i] as i128 + r[i]).pow(2) - (w[j] as i128 + r[j]).pow(2);
            d *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert!(u > 0 && u % d == 0);
    u / d
}
use std::collections::BTreeMap as M;
type R = M<usize, i64>;
const P: i64 = 65521;
fn inc(r: &mut R, i: usize, f: i64) {
    let a = r.entry(i).or_default();
    *a = (*a + f) % P;
    if *a == 0 {
        r.remove(&i);
    }
}
fn sg(k: usize) -> i64 {
    1 - 2 * (k.count_ones() as i64 % 2)
}
fn act(m: usize, a: usize) -> Option<(usize, i64)> {
    let ann = a.count_ones() % 2 == 1;
    let pos = if ann { 31 ^ a } else { a };
    let bit = 1 << (pos / 2);
    if (m & bit != 0) != ann {
        return None;
    }
    Some((
        m ^ bit,
        sg(m & (bit - 1)) * if ann { sg(a & 21) } else { 1 },
    ))
}
fn raise(r: R, root: usize, even: &[usize]) -> R {
    let mut out = R::new();
    for (m, v) in r {
        for &a in even {
            if m >> (a / 2) & 1 == 0 {
                continue;
            }
            let b = if root == 4 {
                if a & 24 != 0 {
                    continue;
                }
                a + 24
            } else {
                if a >> root & 3 != 2 {
                    continue;
                }
                a ^ (3 << root)
            };
            let (x, f) = (m ^ (1 << (a / 2)), sg(m & ((1 << (a / 2)) - 1)));
            if let Some((y, g)) = act(x, b) {
                inc(&mut out, y, v * f * g)
            }
        }
    }
    out
}
fn rk(rows: M<(usize, usize, usize), R>) -> usize {
    let mut piv = M::<usize, R>::new();
    for mut r in rows.into_values() {
        while let Some((&i, &f)) = r.first_key_value() {
            if let Some(t) = piv.get(&i) {
                let a = t[&i];
                for z in r.values_mut() {
                    *z = *z * a % P
                }
                for (&j, &u) in t {
                    inc(&mut r, j, -f * u)
                }
            } else {
                piv.insert(i, r);
                break;
            }
        }
    }
    piv.len()
}
fn main() {
    let even = (0usize..32)
        .filter(|x| x.count_ones() % 2 == 0)
        .collect::<Vec<_>>();
    let mut tabs = M::<[i64; 5], Vec<(usize, usize)>>::new();
    for m in 0..65536usize {
        if act(m, 0).is_some() || act(m, 16).is_some() {
            continue;
        }
        let wt: [i64; 5] = std::array::from_fn(|i| {
            even.iter()
                .filter(|&&k| m >> (k / 2) & 1 != 0)
                .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                .sum()
        });
        for h in 0..5 {
            let mut u = wt.map(|x| x + 4);
            u[4] -= 2 * h as i64;
            if u[..4].windows(2).all(|w| w[0] >= w[1]) && u[3] >= u[4].abs() {
                tabs.entry(u).or_default().push((h, m));
            }
        }
    }
    let mut tot = 0;
    let mut var = 0;
    println!("weights={}", tabs.len());
    for (u, vs) in tabs {
        let n = vs.len();
        var += n;
        let mut eq = M::<(usize, usize, usize), R>::new();
        for (i, &(h, m)) in vs.iter().enumerate() {
            for j in 0..5 {
                let mut r = R::from([(m, 1)]);
                let l = match j {
                    3 => h,
                    4 => 4 - h,
                    _ => 0,
                };
                for _ in 0..=l {
                    r = raise(r, j, &even)
                }
                for (t, y) in r {
                    inc(eq.entry((j, h, t)).or_default(), i, y)
                }
            }
            for j in 0..4 {
                for d in 0..2 {
                    if let Some((t, f)) = act(m, (1 << j) + 16 * d) {
                        inc(
                            eq.entry((5 + j, h + d, t)).or_default(),
                            i,
                            if d == 0 { f } else { -f },
                        )
                    }
                }
            }
        }
        let k = n - rk(eq);
        if k != 0 {
            let x = dim(u);
            tot += x * k as i128;
            println!("{u:?} vars={n} dim={x} mult<={k}");
        }
    }
    println!("total variables {var}; upper={tot}");
}
