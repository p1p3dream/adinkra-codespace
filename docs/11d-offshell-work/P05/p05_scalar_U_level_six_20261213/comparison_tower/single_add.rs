// Independent tensor-coordinate reader, prime test followed by exact
// integer substitution. Uses complementary monomials and reverse pivots.
use std::collections::BTreeMap;
type K = [u8; 5];
type R = BTreeMap<K, i64>;
const P: i64 = 65521;
fn add(r: &mut R, mut k: K, n: i64) {
    k[1..].sort_unstable();
    *r.entry(k).or_default() += n;
}
fn words(h: [i32; 5]) -> Vec<K> {
    let mut w = vec![];
    for a in 0u8..32 {
        for b in 0u8..32 {
            for c in b..32 {
                for d in c..32 {
                    let mut e = 0;
                    let mut fail = false;
                    for i in 0..5 {
                        let j = (h[i] + 5) / 2
                            - [a, b, c, d]
                                .into_iter()
                                .map(|m| ((m >> i) & 1) as i32)
                                .sum::<i32>();
                        if !(0..=1).contains(&j) {
                            fail = true;
                            break;
                        }
                        e |= (j as u8) << i;
                    }
                    if !fail && e >= d {
                        w.push([a, b, c, d, e]);
                    }
                }
            }
        }
    }
    w
}
fn inv(a: i64) -> i64 {
    let (mut v, mut c, mut d) = (a, 1, P - 2);
    while d != 0 {
        if d & 1 != 0 {
            c = c * v % P
        }
        d /= 2;
        v = v * v % P;
    }
    assert_eq!((a * c).rem_euclid(P), 1);
    c
}
fn s(a: u32) -> i64 {
    if a % 2 == 1 {
        -1
    } else {
        1
    }
}
fn main() {
    let dim = std::env::args().nth(1).unwrap();
    let w = match dim.as_str() {
        "5280" => [3, 3, 3, 3, 1],
        "28512" => [5, 3, 3, 1, 1],
        "45056" => [5, 3, 3, 3, 1],
        "91520" => [5, 5, 3, 1, 1],
        "160160" => [5, 5, 3, 3, 1],
        "24960" => [5, 5, 1, 1, 1],
        _ => unreachable!(),
    };
    let mut rel = vec![];
    for i in 0..5 {
        let mut u = w;
        u[i] += 2;
        if i != 4 {
            u[i + 1] -= 2
        }
        for k in words(u) {
            let mut r = R::new();
            for j in 0..5 {
                if k[j] >> i & 3 == 1 {
                    let mut y = k;
                    y[j] ^= if i == 4 { 16 } else { 3 << i };
                    add(&mut r, y, 1)
                }
            }
            rel.push(r);
        }
    }
    // Complementary ordered pairs, vector weights +-e_d and 0;
    // sign by wedge shuffle and reversal with the extra parity sign.
    let mut groups = BTreeMap::<(u8, u8, u8, i8), R>::new();
    for k in words(w) {
        let mut seen = vec![];
        for j in 1..5 {
            for l in j + 1..5 {
                let a = k[j];
                let b = k[l];
                if seen.contains(&(a, b)) {
                    continue;
                }
                seen.push((a, b));
                let mut rest = vec![];
                for t in 1..5 {
                    if t != j && t != l {
                        rest.push(k[t])
                    }
                }
                let d = 31 ^ (a ^ b);
                if d.count_ones() > 1 {
                    continue;
                }
                let flag = if d == 0 {
                    0
                } else if d & a != 0 {
                    (1 + d.trailing_zeros()) as i8
                } else {
                    -((1 + d.trailing_zeros()) as i8)
                };
                let q = 31 - a;
                let mut swaps = 0;
                for t in 0..5 {
                    if a >> t & 1 == 1 {
                        swaps += (q & ((1 << t) - 1)).count_ones()
                    }
                }
                let n = a.count_ones();
                let z = if d == 0 {
                    q.count_ones()
                } else {
                    (q & (d - 1)).count_ones()
                };
                let f = s(n * (n + 1) / 2 + swaps + z);
                add(
                    groups.entry((k[0], rest[0], rest[1], flag)).or_default(),
                    k,
                    if a == b { f } else { 2 * f },
                );
            }
        }
    }
    rel.extend(groups.into_values());
    let mut basis = BTreeMap::<K, R>::new();
    for mut r in rel.iter().rev().cloned() {
        while let Some((&k, &x)) = r.last_key_value() {
            if x == 0 {
                r.remove(&k);
                continue;
            }
            if let Some(b) = basis.get(&k) {
                for (&j, &c) in b {
                    let n = (r.get(&j).copied().unwrap_or(0) - c * x) % P;
                    if n == 0 {
                        r.remove(&j);
                    } else {
                        r.insert(j, n);
                    }
                }
            } else {
                let y = inv(x);
                for v in r.values_mut() {
                    *v = *v * y % P
                }
                basis.insert(k, r);
                break;
            }
        }
    }
    let all = words(w);
    let free = all
        .iter()
        .filter(|k| !basis.contains_key(*k))
        .copied()
        .collect::<Vec<_>>();
    assert_eq!(free.len(), 1 + usize::from(dim == "24960"));
    println!(
        "{dim}: {} slots, rank {}, {} relations; free {free:?}",
        all.len(),
        basis.len(),
        rel.len()
    );
    for (idx, &anchor) in free.iter().enumerate() {
        let mut f = R::new();
        for &k in &all {
            let n = if let Some(r) = basis.get(&k) {
                -r.iter()
                    .map(|(j, &x)| x * f.get(j).copied().unwrap_or(0))
                    .sum::<i64>()
                    % P
            } else {
                i64::from(k == anchor)
            };
            f.insert(k, n);
        }
        let q = (1i64..=2048)
            .find(|&scale| {
                rel.iter().all(|r| {
                    r.iter()
                        .map(|(k, &a)| a * ((f[k] * scale + P / 2).rem_euclid(P) - P / 2))
                        .sum::<i64>()
                        == 0
                })
            })
            .unwrap();
        let mut out = String::new();
        for (k, x) in &mut f {
            *x = (*x * q + P / 2).rem_euclid(P) - P / 2;
            if *x != 0 {
                out += &format!("{} {} {} {} {} {}\n", k[0], k[1], k[2], k[3], k[4], x)
            }
        }
        for r in &rel {
            assert_eq!(r.iter().map(|(k, &x)| x * f[k]).sum::<i64>(), 0)
        }
        println!("row {idx} scale {q}, support {}", out.lines().count());
        let name = format!("aux{dim}_{idx}.tsv");
        assert!(!std::path::Path::new(&name).exists());
        std::fs::write(name, out).unwrap();
    }
}
