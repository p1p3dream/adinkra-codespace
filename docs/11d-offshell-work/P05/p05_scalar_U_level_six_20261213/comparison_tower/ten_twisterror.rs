// Exhaust the small spinorial twists (doubled coordinates).
use std::collections::BTreeMap;
type W = [i32; 5];
fn main() {
    let mut f = BTreeMap::from([([0i32; 5], 1i64)]);
    for l in (0u32..32).filter(|i| i.count_ones() % 2 == 0) {
        for (a, r) in f.clone() {
            let b: W = std::array::from_fn(|j| a[j] + 1 - 2 * ((l >> j & 1) as i32));
            *f.entry(b).or_default() += r;
        }
    }
    assert_eq!(f.values().sum::<i64>(), 65536);
    let mut cnt = 0;
    let mut good = 0;
    let mut possible = 0;
    for a in (1..=13).step_by(2) {
        for b in (1..=a).step_by(2) {
            for c in (1..=b).step_by(2) {
                for d in (1..=c).step_by(2) {
                    for e in (1..=d).step_by(2) {
                        let mu = [a, b, c, d, e];
                        let degree = (mu.iter().sum::<i32>() as usize + 15) / 2;
                        let mut p = vec![0i64; degree + 1];
                        for (x, r) in &f {
                            if x[0] % 2 == 0 {
                                continue;
                            }
                            let mut j = 0;
                            let mut m = 0;
                            for l in 0..5 {
                                let h = (x[l] + mu[l]).unsigned_abs() as usize / 2;
                                if h > 0 {
                                    m += 1;
                                    j += h - 1;
                                }
                            }
                            let mut q = 1;
                            for l in 0..=m {
                                p[j + l] +=
                                    r * (1 << (5 - m)) * q * if (m + l) % 2 == 0 { 1 } else { -1 };
                                q = q * (m - l) as i64 / (l + 1) as i64;
                            }
                        }
                        for _ in 0..4 {
                            for i in 1..p.len() {
                                p[i] -= p[i - 1];
                            }
                        }
                        assert_eq!(p.iter().sum::<i64>(), 2 * f.get(&mu).unwrap_or(&0));
                        let top = (mu.iter().sum::<i32>() as usize + 15) / 2 - 4;
                        assert_eq!(p[top], 1);
                        assert!(p[top + 1..].iter().all(|&x| x == 0));
                        if p.iter().all(|&x| x >= 0) {
                            good += 1;
                        }
                        cnt += 1;
                        if p[3..].iter().all(|&x| x >= 0) {
                            println!("tail ok {mu:?} {:?}", &p[..=top]);
                            if p[2] >= -1 {
                                possible += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!((cnt, good, possible), (462, 1, 1));
    println!("checked {cnt}, nonnegative {good}, with ordinary error budget {possible}");
}
