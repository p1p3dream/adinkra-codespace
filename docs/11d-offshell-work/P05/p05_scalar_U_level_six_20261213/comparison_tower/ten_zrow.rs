use std::collections::{BTreeMap as Map, BTreeSet as Set};
fn chi(m: u32, k: u32) -> i128 {
    (-1i128).pow(m.count_ones() * k.count_ones() - (m & k).count_ones())
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn short(k: u32) -> u32 {
    if k.count_ones() > 4 {
        511 ^ k
    } else {
        k
    }
}
fn test(i: u32, allowed: u32) {
    let masks: Vec<_> = (0u32..512)
        .filter(|x| matches!(x.count_ones(), 2 | 3))
        .collect();
    let key = |m: u32, k: u32| (m & 3, m.count_ones(), k.min(2), m >> k & 1);
    let mut map = Map::new();
    for &m in &masks {
        for k in 0..9 {
            let l = map.len();
            map.entry(key(m, k)).or_insert(l);
        }
    }
    let n = map.len();
    let mut rows = Set::new();
    for &m in &masks {
        let j = short(m ^ i);
        let g = j.count_ones();
        let a = |k: u32| map[&key(m, k)];
        let mut sum = vec![0; n + 1];
        for k in 0..9 {
            sum[a(k)] += 1;
        }
        rows.insert(sum);
        for bit in 0..=1 {
            let s: Vec<_> = (0u32..9).filter(|&k| j >> k & 1 == bit).collect();
            if s.len() == 0 {
                continue;
            }
            let h = if bit == 1 {
                if g == 1 {
                    0
                } else {
                    g - 1
                }
            } else {
                if g == 4 {
                    4
                } else {
                    g + 1
                }
            };
            if allowed >> (h + 4) & 1 == 0 || h == 0 {
                for &k in &s[1..] {
                    let mut v = vec![0; n + 1];
                    v[a(k)] += 1;
                    v[a(s[0])] -= 1;
                    rows.insert(v);
                }
            }
            if g == 0 || allowed >> g & 1 == 0 {
                let mut v = vec![0; n + 1];
                for &k in &s {
                    v[a(k)] += 1;
                }
                rows.insert(v);
            }
        }
    }
    for q in (0u32..512).filter(|x| matches!(x.count_ones(), 0 | 1 | 4)) {
        for k in 0..9 {
            let mut v = vec![0; n + 1];
            for &m in &masks {
                v[map[&key(m, k)]] += chi(m, q);
            }
            v[n] = (if q == 0 { 15 } else { -1 })
                * (if k == 0 {
                    1
                } else if k == 1 {
                    -1
                } else {
                    0
                });
            rows.insert(v);
        }
    }
    let mut piv = Map::<usize, Vec<i128>>::new();
    let mut hit = false;
    for mut v in rows {
        for (&k, w) in &piv {
            let a = v[k];
            if a == 0 {
                continue;
            }
            let b = w[k];
            for l in 0..=n {
                v[l] = v[l] * b - w[l] * a;
            }
            let d = v.iter().copied().fold(0, gcd).max(1);
            for x in &mut v {
                *x /= d;
            }
        }
        if let Some(p) = v.iter().position(|&x| x != 0) {
            if p == n {
                hit = true;
                break;
            }
            piv.insert(p, v);
        }
    }
    println!("I {i} allow {allowed} cols {n} obstruction {hit}");
}
fn main() {
    for i in [0, 3] {
        for a in [510, 62, 46, 44, 42, 38, 34, 36, 40, 32] {
            test(i, a)
        }
    }
}
