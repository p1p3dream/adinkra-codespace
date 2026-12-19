#[allow(dead_code)]
mod audit {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn price(a: W) -> i64 {
        dim(a, D) * if a[4] == 0 { 1 } else { 2 }
    }
    fn valid(a: W) -> bool {
        a[4] >= 0 && a.windows(2).all(|q| q[0] >= q[1])
    }
    fn step(n: u32) -> W {
        std::array::from_fn(|i| ((n >> i & 1) * 2) as i16)
    }
    fn search(x: &mut C, u: &C, room: i64, extra: &mut C, nodes: &mut i64) -> bool {
        *nodes += 1;
        assert!(*nodes < 1000000);
        let mut best = None;
        let mut rate = 0;
        for (&w, &t) in x.iter() {
            let high = u.get(&w).copied().unwrap_or(0);
            if 0 <= t && t <= high {
                continue;
            }
            let deficit = if t < 0 { -t } else { t - high };
            let mut opts = vec![];
            for n in 0u32..32 {
                if (n.count_ones() & 1 == 0) != (t < 0) {
                    continue;
                }
                let a = add(w, step(n));
                if valid(a) && price(a) <= room {
                    opts.push(a);
                }
            }
            if opts.is_empty() {
                return false;
            }
            let cost = deficit * opts.iter().map(|&a| price(a)).min().unwrap();
            if cost > room {
                return false;
            }
            if cost > rate {
                best = Some(opts);
                rate = cost;
            }
        }
        let Some(mut opts) = best else { return true };
        opts.sort_by_key(|&v| price(v));
        for a in opts {
            let mut y = x.clone();
            for n in 0u32..32 {
                let w = sub(a, step(n));
                if valid(w) {
                    bump(&mut y, w, (-1i64).pow(n.count_ones()));
                }
            }
            if search(&mut y, u, room - price(a), extra, nodes) {
                bump(extra, a, 1);
                return true;
            }
        }
        false
    }
    pub fn go() {
        let mut ext = vec![C::new(); 17];
        bump(&mut ext[0], [0; 5], 1);
        for (i, mask) in (0u32..32).filter(|x| x.count_ones() % 2 == 0).enumerate() {
            let w = std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16 - 1);
            for k in (0..=i).rev() {
                for (v, n) in ext[k].clone() {
                    bump(&mut ext[k + 1], add(w, v), n);
                }
            }
        }
        let mut s = C::new();
        let mut cls = vec![C::new(); 9];
        for (i, a) in ext.into_iter().enumerate() {
            for (v, n) in a {
                bump(&mut s, v, n);
                bump(&mut cls[i.min(16 - i)], v, n);
            }
        }
        for j in 0..5 {
            let mut next = C::new();
            for (w, n) in s {
                for z in [-1, 1] {
                    let mut v = w;
                    v[j] += z;
                    bump(&mut next, v, n * z as i64);
                }
            }
            s = next;
            s.retain(|_, x| *x != 0);
        }
        let mut total = C::new();
        let mut cols = vec![];
        for a in cls {
            let mass = a.values().sum::<i64>();
            let mut b = C::new();
            for (w, n) in d_ht(a) {
                for (&v, &m) in &s {
                    if let Some((y, t)) = fold(add(add(w, D), v)) {
                        bump(&mut b, y, n * m * t);
                    }
                }
            }
            b.retain(|_, m| *m != 0);
            assert_eq!(
                b.iter().map(|(&v, &k)| dim(v, B) * k).sum::<i64>(),
                mass * 65536
            );
            for (&w, &n) in &b {
                bump(&mut total, w, n);
            }
            cols.push(b);
        }
        assert!(total.values().all(|&n| n >= 0));
        let mut calls = 0;
        let mut pass = vec![];
        for mask in 1..511 {
            let mut x = C::new();
            for j in 0..9 {
                if mask >> j & 1 != 0 {
                    for (&w, &n) in &cols[j] {
                        bump(&mut x, w, n);
                    }
                }
            }
            let mut e = C::new();
            if search(&mut x, &total, 29062, &mut e, &mut calls) {
                let bill = e.iter().map(|(&w, &n)| price(w) * n).sum::<i64>();
                println!("mask {mask} bill {bill}: {e:?}");
                pass.push((mask, bill));
            }
        }
        println!("510 nontrivial whole-level unions, {calls} nodes, survivors at <=29062 {pass:?}");
        assert_eq!(pass, [(2, 29062)]);
    }
}
fn main() {
    audit::go()
}
