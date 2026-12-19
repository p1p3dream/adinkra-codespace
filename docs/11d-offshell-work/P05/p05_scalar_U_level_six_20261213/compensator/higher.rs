#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn price(w: W) -> i64 {
        dim(w, D) * if w[4] != 0 { 2 } else { 1 }
    }
    fn types(w: W, start: usize, cap: i64, m: &mut Vec<W>) {
        if price(w) > cap {
            return;
        }
        m.push(w);
        for i in start..5 {
            let mut x = w;
            if i < 4 {
                for t in &mut x[..=i] {
                    *t += 2
                }
            } else {
                for t in &mut x {
                    *t += 1
                }
            }
            types(x, i, cap, m)
        }
    }
    fn fresh_scan(
        i: usize,
        amt: i64,
        p: &[i64],
        q: &mut [i64],
        cols: &[Vec<i64>],
        goal: &[i64],
        hist: &mut [usize; 8],
    ) {
        if i > 1 {
            for k in 0..=(1343 - amt) / p[i] {
                q[i] = k;
                fresh_scan(i - 1, amt + k * p[i], p, q, cols, goal, hist)
            }
            return;
        }
        hist[0] += 1;
        if q[6] + q[11] + q[12] + q[13] + q[14] > 0 {
            return;
        }
        if q[10] > 0 {
            return;
        }
        if q[4] > 0 {
            if q[9] < q[4] {
                return;
            }
        } else if q[9] > 0 && q[7] + q[8] < q[9] {
            return;
        }
        hist[1] += 1;
        let mut affine = vec![];
        for j in 0..goal.len() {
            let d = goal[j] - (2..q.len()).map(|l| q[l] * cols[l][j]).sum::<i64>();
            if cols[0][j] == 0 && cols[1][j] == 0 {
                if d > 0 {
                    return;
                }
            } else {
                affine.push((cols[0][j], cols[1][j], d));
            }
        }
        hist[2] += 1;
        for t in 0..=(1343 - amt) / 10 {
            let base = amt + 10 * t;
            let mut lo = (1121 - base).max(0);
            let mut hi = 1343 - base;
            for &(a, b, d) in &affine {
                let w = d - b * t;
                if a > 0 {
                    lo = lo.max(-(-w).div_euclid(a));
                } else if a < 0 {
                    hi = hi.min((-w).div_euclid(-a));
                } else if w > 0 {
                    hi = -1
                }
                if hi < lo {
                    break;
                }
            }
            if lo > hi {
                continue;
            }
            q[1] = t;
            for s in lo..=hi {
                q[0] = s;
                if q.iter().filter(|&&e| e > 0).count() < 4 {
                    continue;
                }
                let n = if q[4] > 0 {
                    4
                } else if q[9] > 0 {
                    3
                } else {
                    2
                };
                hist[n + 2] += 1;
                println!("{} {n} {q:?}", base + s)
            }
        }
    }
    pub fn run() {
        let cap: i64 = 1343;
        let mut labels = vec![];
        types([0; 5], 0, cap, &mut labels);
        labels.sort_by_key(|&w| price(w));
        let mut ch = C::new();
        bump(&mut ch, [0; 5], 1);
        for mask in (0u32..32).filter(|i| i.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16 - 1);
            for (v, m) in ch.clone() {
                bump(&mut ch, add(w, v), m)
            }
        }
        for j in 0..5 {
            let a = std::mem::take(&mut ch);
            for (w, m) in a {
                for s in [-1, 1] {
                    let mut x = w;
                    x[j] += s;
                    bump(&mut ch, x, m * s as i64)
                }
            }
            ch.retain(|_, m| *m != 0);
        }
        let mut tags = std::collections::BTreeSet::new();
        let mut deficit = C::new();
        // field - old parameter + reducibility - scalar
        for (w, k) in [
            ([4, 0, 0, 0, 0], 1),
            ([2, 2, 2, 0, 0], 1),
            ([3, 1, 1, 1, 1], 1),
            ([2, 2, 0, 0, 0], -1),
        ] {
            bump(&mut deficit, w, k);
            tags.insert(w);
        }
        let mut ls = vec![];
        for (i, &w) in labels.iter().enumerate() {
            let mut a = C::new();
            for sign in [1, -1] {
                if w[4] == 0 && sign < 0 {
                    continue;
                }
                let mut y = w;
                y[4] *= sign;
                for (&v, &m) in &ch {
                    if let Some((b, k)) = fold(add(add(y, D), v)) {
                        bump(&mut a, b, m * k)
                    }
                }
            }
            a.retain(|_, m| *m != 0);
            assert_eq!(
                a.iter().map(|(&v, &k)| dim(v, B) * k).sum::<i64>(),
                price(w) * 65536
            );
            for (&v, &k) in &a {
                if k < 0 {
                    tags.insert(v);
                }
            }
            println!("{i} {w:?} {}", price(w));
            ls.push(a);
        }
        let sample = |a: &C| {
            tags.iter()
                .map(|v| a.get(v).copied().unwrap_or(0))
                .collect::<Vec<_>>()
        };
        let prices: Vec<_> = labels.iter().copied().map(price).collect();
        let v: Vec<_> = ls.iter().map(sample).collect();
        assert_eq!(
            prices,
            [1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320, 660, 770, 945, 1120]
        );
        assert_eq!(labels[6], [6, 0, 0, 0, 0]);
        let mut hist = [0; 8];
        fresh_scan(
            labels.len() - 1,
            0,
            &prices,
            &mut vec![0; labels.len()],
            &v,
            &sample(&deficit),
            &mut hist,
        );
        println!("hist {hist:?}");
    }
}
fn main() {
    calc::run();
}
