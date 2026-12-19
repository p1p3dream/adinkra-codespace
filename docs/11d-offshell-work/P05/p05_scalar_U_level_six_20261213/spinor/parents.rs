#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn exterior(v: &[W], k: usize) -> C {
        let mut c = vec![C::new(); k + 1];
        bump(&mut c[0], [0; 5], 1);
        for &x in v {
            for j in (1..=k).rev() {
                for (w, n) in c[j - 1].clone() {
                    bump(&mut c[j], add(w, x), n);
                }
            }
        }
        c.pop().unwrap()
    }
    fn tensor(a: &C, b: &C) -> C {
        let mut u = C::new();
        for (&w, &n) in a {
            for (&v, &m) in b {
                bump(&mut u, add(w, v), n * m);
            }
        }
        u
    }
    fn fold_d(x: W) -> Option<(W, i64)> {
        let mut a = x.map(i16::abs);
        let mut s = 1;
        for i in 0..5 {
            for j in 0..i {
                if a[i] == a[j] {
                    return None;
                }
                if a[i] > a[j] {
                    a.swap(i, j);
                    s = -s;
                }
            }
        }
        if x.iter().filter(|&&r| r < 0).count() % 2 == 1 {
            a[4] = -a[4]
        }
        Some((sub(a, D), s))
    }
    fn choose(k: usize) -> i64 {
        (1..=k).fold(1, |s, i| s * (17 - i) as i64 / i as i64)
    }
    pub fn run() {
        let all: Vec<W> = (0u32..32)
            .map(|m| std::array::from_fn(|j| 1 - 2 * ((m >> j & 1) as i16)))
            .collect();
        let osc: Vec<_> = all
            .iter()
            .enumerate()
            .filter(|(i, _)| i.count_ones() % 2 == 0)
            .map(|(_, &x)| x)
            .collect();
        let base: Vec<_> = (0..=8).map(|i| d_ht(exterior(&osc, i))).collect();
        let v: Vec<_> = (0..10)
            .map(|i| {
                std::array::from_fn(|j| {
                    if i / 2 == j {
                        2 - 4 * (i % 2) as i16
                    } else {
                        0
                    }
                })
            })
            .collect();
        let mut u = v.clone();
        u.push([0; 5]);
        let p = exterior(&all, 1);
        let h = tensor(&p, &exterior(&v, 1));
        let c = exterior(&u, 3);
        let mut joint = h.clone();
        for (&w, &m) in &c {
            bump(&mut joint, w, m);
        }
        for (label, a) in [("Psi", p), ("H320", h), ("C165", c), ("H320+C165", joint)] {
            let size = a.values().sum::<i64>();
            let width = a.keys().map(|w| w[0]).max().unwrap();
            let mut r = Map::<W, [i64; 9]>::new();
            for (j, e) in base.iter().enumerate() {
                let mut t = C::new();
                for (&w, &n) in e {
                    for (&v, &m) in &a {
                        if let Some((l, b)) = fold_d(add(add(w, v), D)) {
                            bump(&mut t, l, m * n * b);
                        }
                    }
                }
                assert_eq!(
                    t.iter().map(|(&w, &n)| dim(w, D) * n).sum::<i64>(),
                    size * choose(j)
                );
                for (mut w, n) in t {
                    assert!(n >= 0);
                    if n == 0 {
                        continue;
                    }
                    w[4] = w[4].abs();
                    r.entry(w).or_default()[j] += n;
                }
            }
            let mut count = 0;
            for (&w, l) in &r {
                let m = dim(w, D) * if w[4] != 0 { 2 } else { 1 };
                let mut match_ = vec![];
                for (k, y) in [(44, [4, 0, 0, 0]), (84, [2, 2, 2, 0]), (128, [3, 1, 1, 1])] {
                    if (0..4).all(|i| w[i] >= y[i] && y[i] >= w[i + 1] && (w[i] - y[i]) % 2 == 0) {
                        match_.push(k)
                    }
                }
                if match_.is_empty() {
                    continue;
                }
                let mut d = 0;
                let mut n = 0;
                for j in (0..=8).rev() {
                    if l[j] != 0 {
                        n += if j == 8 { 1 } else { 2 };
                        d = d.max(j + n - 1)
                    }
                }
                let bound = (0..=d).map(|i| choose(i).min(choose(d - i))).sum::<i64>() * size;
                if 2 * (w[0] - width) > d as i16 || m > bound {
                    continue;
                }
                let cap = (2 * l.iter().sum::<i64>() - l[8]) * dim(w, D) / m;
                println!("{label} N={m} wt={w:?} match={match_:?} cap={cap} envelope={l:?} d={d}");
                count += 1;
            }
            println!("{label} size {size}, {} types up to conjugation, {count} single-type necessary survivors",r.len());
        }
    }
}
fn main() {
    calc::run()
}
