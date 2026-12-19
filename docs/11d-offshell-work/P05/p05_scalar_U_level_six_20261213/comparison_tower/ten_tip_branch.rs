mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }
    // Count the full interval and compare to the number of matching keys, without constructing the branch list.
    fn price(a: &Table, i: usize) -> i64 {
        let w = a.keys[i];
        let d = [w[1], w[2], w[3], w[4], w[0] % 2];
        let cnt = d.windows(2).map(|z| 1 + (z[0] - z[1]) / 2).product::<i64>();
        let mut hit = 0;
        let mut pr = 0;
        for &q in &a.keys {
            if q[0] == w[0] && (1..=4).all(|j| d[j] <= q[j] && q[j] <= d[j - 1]) {
                hit += 1;
                pr += dim(q);
            }
        }
        if cnt == hit {
            pr
        } else {
            i64::MAX / 3
        }
    }

    fn price15(
        a: &Table,
        s: i64,
        x: &mut Row,
        lim: &mut i64,
        best: &mut Vec<usize>,
        rows: &[Row],
        n: &mut usize,
        seen: &mut Set<Row>,
    ) {
        if s >= *lim || !seen.insert(*x) {
            return;
        }
        *n += 1;
        assert!(*n < 100000);
        let mut keys: Vec<_> = (0..N).filter(|&i| x[i] != 0).collect();
        let mut opt: Option<Vec<usize>> = None;
        for r in rows {
            if keys.iter().map(|&i| x[i] * r[i]).sum::<i64>() >= 0 {
                continue;
            }
            let v = (0..77)
                .filter(|&i| r[i] > 0 && x[i] < a.cap[i] && s + dim(a.keys[i]) < *lim)
                .collect::<Vec<_>>();
            if v.is_empty() {
                return;
            }
            if opt.as_ref().map_or(true, |t| v.len() < t.len()) {
                opt = Some(v)
            }
        }
        if opt.is_none() {
            for c in constraints(a).iter().skip(a.rows.len()) {
                if keys.iter().map(|&i| x[i] * c[i]).sum::<i64>() < 0 {
                    let v = (0..77)
                        .filter(|&i| c[i] > 0 && x[i] < a.cap[i] && s + dim(a.keys[i]) < *lim)
                        .collect::<Vec<_>>();
                    if v.is_empty() {
                        return;
                    }
                    if opt.as_ref().map_or(true, |z| z.len() > v.len()) {
                        opt = Some(v)
                    }
                }
            }
            for (w, t) in &a.pf {
                if w[4] == 0 {
                    continue;
                }
                let row = a.rows.get(w).copied().unwrap_or([0; N]);
                if keys.iter().map(|&i| row[i] * x[i]).sum::<i64>() != 0 {
                    continue;
                }
                let sign = keys.iter().map(|&i| t[i] * x[i]).sum::<i64>().signum();
                if sign == 0 {
                    continue;
                }
                let v = (0..77)
                    .filter(|&i| {
                        (row[i] > 0 || sign * t[i] < 0)
                            && x[i] < a.cap[i]
                            && s + dim(a.keys[i]) < *lim
                    })
                    .collect::<Vec<_>>();
                if v.is_empty() {
                    return;
                }
                if opt.as_ref().map_or(true, |z| z.len() > v.len()) {
                    opt = Some(v)
                }
            }
        }
        if opt.is_none() && keys.len() >= 8 {
            *lim = s;
            keys = keys.iter().flat_map(|&i| vec![i; x[i] as usize]).collect();
            *best = keys;
            return;
        }
        let mut candidates = opt.unwrap_or_else(|| {
            (0..77)
                .filter(|&i| x[i] == 0 && x[i] < a.cap[i] && s + dim(a.keys[i]) < *lim)
                .collect()
        });
        candidates.sort_by_key(|&i| dim(a.keys[i]));
        for i in candidates {
            x[i] += 1;
            price15(a, s + dim(a.keys[i]), x, lim, best, rows, n, seen);
            x[i] -= 1
        }
    }
    pub fn run() {
        let a = data();
        for d in [0, 1] {
            let mut r = a.rows.values().copied().collect::<Vec<_>>();
            if d == 0 {
                let mut row = a.rows[&[12, 0, 0, 0, 0]];
                for i in 0..N {
                    row[i] += a.rows[&[14, 2, 0, 0, 0]][i]
                }
                row[77] -= 1;
                r.push(row);
            }
            for w in [[14, 2, 2, 0, 0], [14, 2, 2, 2, 0]] {
                let mut row = a.rows[&w];
                row[77] -= 2 + d;
                r.push(row)
            }
            for h in 1..=3 {
                let mut row = [0; N];
                let mut w = [13, 1, 1, 1, 1];
                w[1..=h].fill(3);
                for i in 27..42 {
                    row[i] = a.rows[&w][i]
                }
                if h == 2 {
                    row[77] = -1
                }
                r.push(row);
            }
            let mut best = vec![];
            let mut lim = 48675;
            let mut n = 0;
            let mut x = [0; N];
            x[77] = 1;
            x[104] = d;
            price15(
                &a,
                dim(a.keys[77]) + d * dim(a.keys[104]),
                &mut x,
                &mut lim,
                &mut best,
                &r,
                &mut n,
                &mut Set::new(),
            );
            println!(
                "height {} lower {lim} relaxed minimum {best:?} nodes {n}",
                15 + d
            )
        }
    }
}
fn main() {
    audit::run()
}
