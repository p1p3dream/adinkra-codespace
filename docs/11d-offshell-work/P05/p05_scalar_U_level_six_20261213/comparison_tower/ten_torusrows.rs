// Doubled B5 weight coordinates. Signed endpoint functional on the minimal twist.
use std::collections::BTreeMap;
type W = [i32; 5];
fn dom(mut a: W) -> W {
    a = a.map(i32::abs);
    a.sort_by(|x, y| y.cmp(x));
    a
}
fn norm(a: W) -> i32 {
    a.iter().map(|&x| x * x).sum()
}
fn c(a: W) -> i32 {
    norm(a)
        + a.iter()
            .enumerate()
            .map(|(i, &x)| x * (18 - 4 * i as i32))
            .sum::<i32>()
}
fn main() {
    let letters: Vec<W> = (0u32..32)
        .filter(|m| m.count_ones() % 2 == 0)
        .map(|m| std::array::from_fn(|i| 1 - 2 * ((m >> i & 1) as i32)))
        .collect();
    let mut w = BTreeMap::from([([1; 5], 1i128)]);
    for l in letters {
        for (a, r) in w.clone() {
            *w.entry(std::array::from_fn(|i| a[i] + l[i])).or_default() += r;
        }
    }
    assert_eq!(w.values().sum::<i128>(), 65536);
    for j in 0..5 {
        for (a, r) in std::mem::take(&mut w) {
            for (v, m) in [(-2, -1), (0, 2), (2, -1)] {
                let mut b = a;
                b[j] += v;
                *w.entry(b).or_default() += m * r;
            }
        }
    }
    let mut folded = BTreeMap::<W, i128>::new();
    for (a, r) in w {
        *folded.entry(dom(a)).or_default() += r;
    }
    let mut labels = Vec::new();
    for a in 0..=9 {
        for b in (0..=a).rev().step_by(2) {
            for d in (0..=b).rev().step_by(2) {
                for e in (0..=d).rev().step_by(2) {
                    for f in (0..=e).rev().step_by(2) {
                        labels.push([a, b, d, e, f]);
                    }
                }
            }
        }
    }
    labels.sort_by_key(|&a| -norm(a));
    let mut roots = Vec::new();
    for j in 0..5 {
        let mut v = [0; 5];
        v[j] = 2;
        roots.push(v);
        for k in j + 1..5 {
            for s in [-2, 2] {
                v[k] = s;
                roots.push(v);
                v[k] = 0;
            }
        }
    }
    let mut count = 0;
    for &a in &labels {
        let mut mult = BTreeMap::from([(a, 1i128)]);
        for &b in &labels {
            if a[0] % 2 != b[0] % 2 || norm(b) >= norm(a) || c(b) >= c(a) {
                continue;
            }
            let mut num = 0;
            for l in &roots {
                let mut u = b;
                loop {
                    for i in 0..5 {
                        u[i] += l[i];
                    }
                    if norm(u) > norm(a) {
                        break;
                    }
                    if let Some(&n) = mult.get(&dom(u)) {
                        num += 2 * n * (0..5).map(|i| u[i] * l[i]).sum::<i32>() as i128;
                    }
                }
            }
            let den = (c(a) - c(b)) as i128;
            assert_eq!(num % den, 0);
            if num > 0 {
                mult.insert(b, num / den);
            }
        }
        let answer: i128 = mult
            .iter()
            .map(|(b, n)| folded.get(b).unwrap_or(&0) * n)
            .sum();
        let dim: i128 = mult
            .iter()
            .map(|(b, n)| {
                let mut orbit = 120i128;
                for j in 0..5 {
                    if b[j] > 0 {
                        orbit *= 2;
                    }
                }
                let mut d = 1;
                for j in 0..5 {
                    d *= 1 + (0..j).filter(|&k| b[k] == b[j]).count() as i128;
                }
                orbit / d * n
            })
            .sum();
        let rho = [9, 7, 5, 3, 1];
        let mut lhs = dim;
        let mut rhs = 1i128;
        for i in 0..5 {
            lhs *= rho[i] as i128;
            rhs *= (rho[i] + a[i]) as i128;
            for j in i + 1..5 {
                lhs *= (rho[i] * rho[i] - rho[j] * rho[j]) as i128;
                rhs *= ((rho[i] + a[i]).pow(2) - (rho[j] + a[j]).pow(2)) as i128;
            }
        }
        assert_eq!(lhs, rhs);
        if a[1] <= 1 || answer < 0 {
            println!("{a:?} dim {dim} endpoint {answer}");
        }
        if answer < 0 {
            count += 1;
        }
    }
    println!("{} B5 characters, {count} negative", labels.len());
}
