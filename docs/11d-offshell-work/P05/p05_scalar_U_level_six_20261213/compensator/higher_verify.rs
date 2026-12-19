#[allow(dead_code)]
mod scan {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/audit.rs");
    // Unequal conjugate weights give ordered pairs. Enumerate the small finite
    // domain directly, including both signs in the character.
    fn cols(a: W) -> i64 {
        dim(a) * if a[4] > 0 { 2 } else { 1 }
    }
    fn table(s: &C, w: W) -> C {
        let rho = [8, 6, 4, 2, 0];
        let mut c = C::new();
        for parity in [1, -1] {
            if parity < 0 && w[4] == 0 {
                continue;
            }
            let mut x = w;
            x[4] *= parity;
            for (&v, &n) in s {
                let mut y = plus(plus(x, rho), v);
                let mut sign = 1;
                let neg = y.iter().filter(|&&z| z < 0).count();
                y = y.map(i32::abs);
                for j in 1..5 {
                    for i in (1..=j).rev() {
                        if y[i - 1] < y[i] {
                            y.swap(i, i - 1);
                            sign *= -1;
                        }
                    }
                }
                if y.windows(2).any(|t| t[0] == t[1]) {
                    continue;
                }
                if neg % 2 == 1 {
                    y[4] *= -1
                }
                put(&mut c, plus(y, [-8, -6, -4, -2, 0]), sign * n);
            }
        }
        assert!(c.values().all(|&m| m >= 0));
        assert_eq!(
            c.iter().map(|(&x, &n)| dim(x) * n).sum::<i64>(),
            65536 * cols(w)
        );
        lift(c)
    }
    use std::collections::BTreeSet;
    fn audit(
        i: usize,
        budget: i64,
        q: &mut [i64; 15],
        sizes: &[i64],
        rows: &[(W, Vec<i64>, i64)],
        out: &mut BTreeSet<[i64; 15]>,
        stat: &mut [usize; 8],
    ) {
        if i >= 2 {
            for n in (0..=budget / sizes[i]).rev() {
                q[i] = n;
                audit(i - 1, budget - n * sizes[i], q, sizes, rows, out, stat);
            }
            return;
        }
        stat[0] += 1;
        if [6, 10, 11, 12, 13, 14].iter().any(|&j| q[j] != 0) {
            return;
        }
        if q[4] > q[9] || q[4] == 0 && q[9] > q[8] + q[7] {
            return;
        }
        let mut residual = vec![];
        for (_, v, d) in rows {
            let r = *d - (2..15).map(|j| v[j] * q[j]).sum::<i64>();
            if v[0].max(v[1]).max(0) * budget < r {
                return;
            }
            if v[0] != 0 || v[1] != 0 {
                residual.push((v[0], v[1], r));
            }
        }
        for n in (0..=budget / 10).rev() {
            q[1] = n;
            let lim = budget - 10 * n;
            for s in (lim - 222).max(0)..=lim {
                if !residual.iter().all(|&(a, b, r)| s * a + n * b >= r) {
                    continue;
                }
                q[0] = s;
                if q.iter().filter(|&&x| x > 0).count() < 4 {
                    continue;
                }
                assert!(out.insert(*q));
                let (c, d, t, u) = (q[9], q[4], q[7], q[8]);
                let f = q[5];
                if d == 0 {
                    let (g1, g2, g3, g4) = (c + q[3] - f + t - u, c + f - t + u, c + t - u, c + u);
                    assert!(c > 0);
                    if g2 + g3 + g4 < 4 * c {
                        stat[1] += 1;
                    } else if c == 1 {
                        assert!(g3 < 2 && g1 < 2);
                        stat[2] += 1;
                    } else {
                        assert_eq!((c, t, u, f, g2, g3, g4), (2, 1, 1, 1, 3, 2, 3));
                        if g1 < 4 {
                            stat[3] += 1;
                        } else {
                            assert_eq!(2 * c + f + u, 6);
                            stat[4] += 1;
                        }
                    }
                } else {
                    let (g2, g3, g4) = (d + c + f - t + u, d + c + t - u, c + u);
                    assert!(d <= 4 && c >= d);
                    if g3 < 3 * d {
                        stat[5] += 1;
                    } else if g3 + g4 < 4 * d + 2 * (c - d) {
                        stat[6] += 1;
                    } else {
                        assert!(g2 + g3 + g4 < 7 * d + 4 * (c - d));
                        stat[7] += 1;
                    }
                }
            }
        }
    }
    pub fn run() {
        let spin: Vec<W> = (0u32..32)
            .filter(|m| m.count_ones() % 2 != 0)
            .map(|b| std::array::from_fn(|i| 1 - 2 * ((b >> i) & 1) as i32))
            .collect();
        let mut s = C::new();
        for b in 0..65536 {
            let mut w = [0; 5];
            for i in 0..16 {
                if b & (1 << i) != 0 {
                    w = plus(w, spin[i])
                }
            }
            put(&mut s, w, 1)
        }
        // First coordinate >=10 has dimension >=769 by the independent Dynkin bound.
        let mut lab = vec![];
        for n in 0..12 {
            for i in (n % 2..=n).step_by(2) {
                for j in (n % 2..=i).step_by(2) {
                    for l in (n % 2..=j).step_by(2) {
                        for k in (n % 2..=l).step_by(2) {
                            let x = [n, i, j, l, k];
                            if n >= 10 {
                                assert!(dim(x) > 1343);
                            }
                            if cols(x) <= 1343 {
                                lab.push(x)
                            }
                        }
                    }
                }
            }
        }
        lab.sort_by_key(|&x| (cols(x), x));
        let sizes: Vec<_> = lab.iter().copied().map(cols).collect();
        println!("labels {lab:?}");
        println!("package sizes {sizes:?}");
        let mut req = C::from([
            ([4, 0, 0, 0, 0], 1),
            ([2, 2, 2, 0, 0], 1),
            ([3, 1, 1, 1, 1], 1),
            ([2, 2, 0, 0, 0], -1),
        ]);
        let a: Vec<_> = lab.iter().map(|&x| table(&s, x)).collect();
        for t in &a {
            for w in t.keys() {
                req.entry(*w).or_default();
            }
        }
        let rows: Vec<_> = req
            .iter()
            .map(|(&w, &m)| {
                (
                    w,
                    a.iter()
                        .map(|t| t.get(&w).copied().unwrap_or(0))
                        .collect::<Vec<_>>(),
                    m,
                )
            })
            .collect();
        assert_eq!(
            sizes,
            [1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320, 660, 770, 945, 1120]
        );
        assert_eq!(lab[6], [2, 2, 2, 2, 0]);
        lab.swap(6, 7);
        let rows = rows
            .into_iter()
            .map(|(w, mut v, b)| {
                v.swap(6, 7);
                (w, v, b)
            })
            .collect::<Vec<_>>();
        let mut out = BTreeSet::new();
        let mut stat = [0; 8];
        audit(14, 1343, &mut [0; 15], &sizes, &rows, &mut out, &mut stat);
        let mut checked = 0;
        for line in include_str!("higher.log")
            .lines()
            .skip(15)
            .take_while(|s| !s.starts_with("hist"))
        {
            let v = line
                .split(|c: char| !c.is_ascii_digit())
                .filter_map(|s| s.parse::<i64>().ok())
                .collect::<Vec<_>>();
            let r: [i64; 15] = v[2..].try_into().unwrap();
            assert_eq!(v[0], r.iter().zip(&sizes).map(|(x, y)| x * y).sum::<i64>());
            assert!(out.remove(&r));
            checked += 1;
        }
        assert!(out.is_empty());
        println!("checked {checked} individual inventories, none missed; suffixes, large, single, double-vector, double-432, skew, joint, descent = {stat:?}");
        println!("component bound {}", 1344 * 65536);
    }
}
fn main() {
    scan::run();
}
