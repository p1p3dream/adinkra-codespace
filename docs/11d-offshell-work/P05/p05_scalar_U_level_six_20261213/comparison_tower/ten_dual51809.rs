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

    fn best(
        a: &Table,
        rows: &[Row],
        ids: &mut Vec<usize>,
        cost: i64,
        limit: &mut i64,
        seen: &mut Set<Vec<usize>>,
        answers: &mut Vec<Vec<usize>>,
    ) {
        if cost >= *limit {
            return;
        }
        let mut k = ids.clone();
        k.sort();
        if !seen.insert(k.clone()) {
            return;
        }
        assert!(seen.len() < 100000);
        let opts: Vec<_> = (0..77)
            .filter(|&i| ids.contains(&77) || i < 17 || i == 27)
            .filter(|&i| {
                dimension(a.keys[i]) + cost < *limit
                    && ids.iter().filter(|&&j| j == i).count() < (a.cap[i] as usize)
            })
            .collect();
        let mut repairs = Vec::new();
        for r in rows {
            if value(r, ids) < 0 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&i| r[i] > 0)
                        .collect::<Vec<_>>(),
                );
            }
        }
        for (w, r) in &a.pf {
            if w[4] == 0 {
                continue;
            }
            let c = a.rows.get(w).copied().unwrap_or([0; N]);
            let y = value(&c, ids);
            if y != 0 {
                continue;
            }
            let t = value(r, ids);
            if t == 0 {
                continue;
            }
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| c[i] > 0 || i128::from(r[i]) * t < 0)
                    .collect::<Vec<_>>(),
            );
        }
        if ids.iter().collect::<Set<_>>().len() < 8 {
            repairs.push(opts.into_iter().filter(|i| !ids.contains(i)).collect());
        }
        if repairs.is_empty() {
            *limit = cost;
            answers.push(k);
            return;
        }
        if repairs.iter().any(|r| r.is_empty()) {
            return;
        }
        for v in &mut repairs {
            v.sort_by_key(|&i| dimension(a.keys[i]));
        }
        repairs.sort_by_key(|v| (-dimension(a.keys[v[0]]), v.len()));
        let mut paid = Set::new();
        let mut l = cost;
        for v in &repairs {
            if v.iter().all(|i| !paid.contains(i)) {
                paid.extend(v.iter().copied());
                l += dimension(a.keys[v[0]])
            }
        }
        if l >= *limit {
            return;
        }
        for &i in &repairs[0] {
            ids.push(i);
            best(
                a,
                rows,
                ids,
                cost + dimension(a.keys[i]),
                limit,
                seen,
                answers,
            );
            ids.pop();
        }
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
        let mut a = data();
        let mut i = 0;
        for l in include_str!("ten_integer.log")
            .lines()
            .filter(|s| s.starts_with("even "))
        {
            let v = nums(l);
            assert_eq!(label(&v), a.keys[i]);
            assert_eq!(v.len() % 6, 5);
            for t in v[5..].chunks(6) {
                assert!(t[4] > 0 && t[4] % 2 == 0);
                a.pf.entry(label(t)).or_insert([0; N])[i] = t[5];
            }
            i += 1;
        }
        assert_eq!(i, N);
        assert_eq!(a.pf.len(), 542);
        let r = constraints(&a);

        let mut counts = M::new();
        for l in include_str!("ten_upper13.log").lines() {
            let v = nums(l);
            if v[1] == 0 || v[2] + v[3] > 0 || v[14] >= 51809 {
                continue;
            }
            let d = &v[4..14];
            assert!(v[1] == 1 || v[1] == 2);
            let x = &v[15..];
            let mut ids = vec![];
            for _ in 0..v[1] {
                ids.extend([28, 29])
            }
            for _ in 0..v[0] {
                ids.extend([27, 28])
            }
            for i in 17..27 {
                for _ in 0..x[i - 17] {
                    ids.push(i)
                }
            }
            let g4 = (x[3] - x[6] + x[8] - x[9]).max(0);
            let g3 = (x[2] - x[5] + x[7] - x[9]).max(0);
            for _ in 0..g4 {
                ids.push(16)
            }
            for _ in 0..g3 {
                ids.push(15)
            }
            let p = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
            assert_eq!(p, v[14] + g4 * 2100 + g3 * 1728);
            let tag = if p >= 51809 {
                "G34"
            } else if d[1] < 0 {
                "H2"
            } else if d[5] == 0
                && d[6] == 0
                && ((v[0] == 0 && v[1] == 1 && (d[4] == 0 || d[3] == 0))
                    || (d[4] == 0 && d[2] < 0)
                    || (d[3] == 0 && (d[4] == 0 || d[2] == 0)))
            {
                "prior structural"
            } else {
                let mut seen = Set::new();
                let mut cutoff = 51809;
                let mut answers = vec![];
                best(&a, &r, &mut ids, p, &mut cutoff, &mut seen, &mut answers);
                if answers.len() == 0 {
                    "vertex"
                } else {
                    println!("H13 {cutoff} {d:?} fixed={ids:?} {answers:?}");
                    "pending"
                }
            };
            *counts.entry(tag).or_insert(0) += 1;
        }
        println!("m13 {counts:?}");
        for d in [0, 1] {
            let mut r = r.clone();
            let mut singlet = a.rows[&[12, 0, 0, 0, 0]];
            for i in 0..N {
                singlet[i] += a.rows[&[14, 2, 0, 0, 0]][i]
            }
            singlet[77] -= 1;
            if d == 0 {
                r.push(singlet);
            }
            let mut seen = Set::new();
            let mut cutoff = 51809;
            let mut answers = vec![];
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
                51809 - 21989 - 660 * d,
                &mut vec![77],
                &mut u,
            );
            let mut init = if d == 0 { vec![77] } else { vec![77, 104] };
            upper(
                &a,
                &z,
                42,
                77,
                51809 - 24992 - 5280 - 660 * d,
                &mut init,
                &mut v,
            );
            println!("{} V {u:?} G {v:?}", 15 + d);
            for l in &u {
                for h in &v {
                    let mut ids = h.clone();
                    ids.extend(l.iter().filter(|&&i| i != 77));
                    let p = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                    if p >= 51809 {
                        continue;
                    }

                    best(&a, &r, &mut ids, p, &mut cutoff, &mut seen, &mut answers);
                }
            }
            println!("{} upper {} {} {answers:?}", 15 + d, cutoff, seen.len());
        }
    }
}
fn main() {
    check::run()
}
