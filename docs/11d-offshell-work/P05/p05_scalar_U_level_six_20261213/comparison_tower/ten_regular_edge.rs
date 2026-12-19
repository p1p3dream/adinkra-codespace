// Exact Clifford controls in the same five-bit model as the charge checks.
mod spin {
    include!("neutral.rs");
    fn g(i: usize, v: S) -> S {
        if i == 10 {
            gamma(10, v)
        } else {
            sum(
                gamma(i % 5, v),
                gamma(i % 5 + 5, v),
                if i < 5 { 1 } else { -1 },
            )
        }
    }
    fn vol(mut v: S, w: usize) -> S {
        for i in 0..11 {
            if w >> i & 1 == 1 {
                v = g(i, v);
            }
        }
        v
    }

    // Signature +++++-----+, with 10 the probe axis.
    fn sg(i: usize) -> i64 {
        if (5..10).contains(&i) {
            -1
        } else {
            1
        }
    }
    // Initial tensor: contraction of blade with vector, then Clifford on spin.
    // 11 times gamma traceless projection, component 10 only.
    fn edge(i: usize, s: S) -> S {
        let mut raw = [[0; 32]; 11];
        for k in 0..11 {
            if i >> k & 1 == 1 {
                let sign = if (i >> (k + 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                raw[k] = vol(s, i ^ (1 << k)).map(|a| sign * sg(k) * a);
            }
        }
        let mut tr = [0; 32];
        for k in 0..11 {
            tr = sum(tr, g(k, raw[k]), sg(k));
        }
        assert_eq!(tr, vol(s, i).map(|a| a * i.count_ones() as i64));
        sum(raw[10].map(|a| 11 * a), g(10, tr), -1)
    }
    pub fn run() {
        for (i, ratio) in [(1027usize, -11), (15, -11)] {
            let mut hits = 0;
            for u in 0..32 {
                let ps = vol(unit(u), i);
                let gs = g(10, ps);
                let pe = edge(i, unit(u));
                for t in 0..32 {
                    let z = pair(unit(t), gs);
                    let v = pair(unit(t), pe);
                    let r = pair(unit(u), g(10, vol(unit(t), i)));
                    assert_eq!(z, r);
                    let denominator = if i == 15 { -4 } else { 8 };
                    assert_eq!(11 * z * denominator + v * ratio, 0);
                    if z != 0 {
                        hits += 1;
                    }
                }
            }
            assert_eq!(hits, 32);
            println!(
                "blade {i}: {hits} hits, projected / direct = {}/11",
                if i == 15 { -4 } else { 8 }
            );
        }
        let mut found = [false; 3];
        let expected = [[0, -64, 32, 48], [0, -56, -104, 152], [2, -36, 84, 0]];
        let mut total = 0;
        for t in 0..32 {
            let mut a = [[0i64; 4]; 32];
            for i in 1usize..2048 {
                let Some(j) = [1, 3, 4, 5].iter().position(|&j| j == i.count_ones()) else {
                    continue;
                };
                let eps = if (i & 992).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                for (p, q) in [(0, t), (t, 0)] {
                    let v = edge(i, unit(p));
                    for u in 0..32 {
                        if v[u] != 0 {
                            a[u][j] += eps * v[u] * pair(unit(q), vol(unit(31 ^ u ^ t), i));
                        }
                    }
                }
            }
            for (u, r) in a.into_iter().enumerate() {
                if r == [0; 4] {
                    continue;
                }
                total += 1;
                for (j, &v) in expected.iter().enumerate() {
                    if !found[j] && (v == r || v == r.map(|x| -x)) {
                        found[j] = true;
                        println!("s 0 t {t} input {} axis 10 output {u}: {r:?}", 31 ^ u ^ t);
                    }
                }
            }
        }
        assert!(found.iter().all(|&x| x));
        println!("nonzero {total}");
    }
}
fn main() {
    spin::run();
}
