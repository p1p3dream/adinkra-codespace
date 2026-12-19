mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }

    fn value(r: &Row, ids: &[usize]) -> i128 {
        ids.iter().map(|&i| i128::from(r[i])).sum()
    }
    fn solve(
        a: &Table,
        rows: &[Row],
        ids: &mut Vec<usize>,
        mut left: i64,
        seen: &mut Set<Vec<usize>>,
        low: bool,
    ) -> Option<Vec<usize>> {
        let mut k = ids.clone();
        k.sort();
        if !seen.insert(k) {
            return None;
        }
        assert!(seen.len() < 100000);
        let opts: Vec<_> = (0..if low { 17 } else { 77 })
            .chain(if low { 27..28 } else { 0..0 })
            .filter(|&i| {
                dimension(a.keys[i]) < left
                    && ids.iter().filter(|&&j| j == i).count() < (a.cap[i] as usize)
            })
            .collect();
        let mut branches: Option<Vec<usize>> = None;
        let mut minprice = 0;
        let mut take = |v: Vec<usize>| {
            let m = v
                .iter()
                .map(|&i| dimension(a.keys[i]))
                .min()
                .unwrap_or(i64::MAX);
            if m > minprice {
                minprice = m;
                branches = Some(v)
            }
        };
        for r in rows {
            if value(r, ids) < 0 {
                take(opts.iter().copied().filter(|&i| r[i] > 0).collect());
            }
        }
        if branches.is_none() {
            for (w, r) in &a.pf {
                if w[4] == 0 {
                    continue;
                }
                let c = a.rows.get(w).copied().unwrap_or([0; N]);
                if value(&c, ids) > 0 {
                    continue;
                }
                let t = value(r, ids);
                if t == 0 {
                    continue;
                }
                let v = opts
                    .iter()
                    .copied()
                    .filter(|&i| c[i] > 0 || i128::from(r[i]) * t < 0)
                    .collect::<Vec<_>>();
                let m = v
                    .iter()
                    .map(|&i| dimension(a.keys[i]))
                    .min()
                    .unwrap_or(i64::MAX);
                if m > minprice {
                    minprice = m;
                    branches = Some(v)
                }
            }
        }
        if branches.is_none() && ids.iter().collect::<Set<_>>().len() < 8 {
            branches = Some(opts.into_iter().filter(|i| !ids.contains(i)).collect())
        }
        let Some(v) = branches else {
            return Some(ids.clone());
        };
        for i in v {
            ids.push(i);
            if let Some(r) = solve(a, rows, ids, left - dimension(a.keys[i]), seen, low) {
                return Some(r);
            }
            ids.pop();
        }
        None
    }
    fn upper(
        a: &Table,
        r: &[Row],
        l: usize,
        h: usize,
        left: i64,
        t: &mut Vec<usize>,
        out: &mut Set<Vec<usize>>,
    ) {
        if let Some(row) = r.iter().find(|row| value(row, t) < 0) {
            for i in l..h {
                let c = dimension(a.keys[i]);
                if row[i] > 0 && c < left {
                    t.push(i);
                    upper(a, r, l, h, left - c, t, out);
                    t.pop();
                }
            }
        } else {
            let mut v = t.clone();
            v.sort();
            out.insert(v);
        }
    }
    pub fn run() {
        let a = data();
        let r = constraints(&a);
        let mut totals = M::new();
        for l in include_str!("ten_upper13.log").lines() {
            let v = nums(l);
            if v[1] == 0 || v[2] + v[3] > 0 || v[14] >= 48675 {
                continue;
            }
            let mut ids = vec![28, 29];
            for _ in 0..v[0] {
                ids.extend_from_slice(&[27, 28])
            }
            for i in 17..27 {
                for _ in 0..v[i - 2] {
                    ids.push(i)
                }
            }
            let p = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
            assert_eq!(p, v[14]);
            assert_eq!(v[1], 1);
            let d = &v[4..14];
            let tag = if d[5] == 0
                && d[6] == 0
                && ((v[0] == 0 && (d[4] == 0 || d[3] == 0))
                    || (v[0] > 0 && d[4] == 0 && d[2] < 0)
                    || (v[0] > 0 && d[3] == 0 && (d[4] == 0 || d[2] == 0)))
            {
                "prior structural"
            } else if d[3] < 0 || d[6] < 0 || d[8] < 0 || d[9] < 0 {
                panic!()
            } else {
                let mut seen = Set::new();
                let e = solve(&a, &r, &mut ids, 48675 - p, &mut seen, true);
                if let Some(z) = e {
                    println!("W candidate {z:?} d {d:?}");
                    "open"
                } else {
                    "vertex"
                }
            };
            *totals.entry(tag).or_insert(0) += 1
        }
        println!("{totals:?}");
        for d in 0..=1 {
            let mut q = vec![];
            for j in 1..=3 {
                let mut w = [13, 1, 1, 1, 1];
                w[1..=j].fill(3);
                let mut row = [0; N];
                row[27..42].copy_from_slice(&a.rows[&w][27..42]);
                if j == 2 {
                    row[77] = -1
                }
                q.push(row)
            }
            let mut z = vec![];
            for j in 2..=3 {
                let mut w = [14, 0, 0, 0, 0];
                w[1..=j].fill(2);
                let mut row = a.rows[&w];
                row[77] -= 2 + d;
                z.push(row)
            }
            let mut u = Set::new();
            let mut v = Set::new();
            upper(
                &a,
                &q,
                27,
                42,
                48675 - 21989 - 660 * d,
                &mut vec![77],
                &mut u,
            );
            let mut init = if d == 0 { vec![77] } else { vec![77, 104] };
            upper(
                &a,
                &z,
                42,
                77,
                48675 - 24992 - 5280 - 660 * d,
                &mut init,
                &mut v,
            );
            println!("{} V {u:?} G {v:?}", 15 + d);
            for l in &u {
                for h in &v {
                    let mut ids = h.clone();
                    ids.extend(l.iter().filter(|&&i| i != 77));
                    let p = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                    if p >= 48675 {
                        continue;
                    }
                    let mut seen = Set::new();
                    let e = solve(&a, &r, &mut ids, 48675 - p, &mut seen, false);
                    println!("price {p} nodes {} hit {e:?}", seen.len());
                }
            }
        }
    }
}
fn main() {
    check::run()
}
