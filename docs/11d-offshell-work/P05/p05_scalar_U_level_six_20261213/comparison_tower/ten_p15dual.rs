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
        let mut g = vec![];
        for h in 0..=4 {
            let mut w = [14, 0, 0, 0, 0];
            w[1..=h].fill(2);
            g.push(a.rows[&w]);
        }
        let allowed = |w: &W| w[0] >= 14 && *w != [14, 0, 0, 0, 0];
        let initial = [28, 29, 44, 44, 45, 77];
        if a.rows
            .iter()
            .filter(|(w, _)| allowed(w))
            .all(|(_, r)| value(r, ids) == value(r, &initial))
        {
            let combined =
                |a1: &Row, k: i64| -> Row { std::array::from_fn(|i| a1[i] - k * g[0][i]) };
            let tight = combined(&a.rows[&[13, 1, 1, 1, 1]], 2);
            for (w, d, bound) in [([12, 2, 2, 0, 0], 2, 1), ([12, 2, 2, 2, 2], 1, 3)] {
                let test = combined(&a.rows[&w], d);
                if value(&tight, ids) == -1 && value(&test, ids) < bound {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&i| {
                                test[i] > 0
                                    || tight[i] != 0
                                    || a.rows.iter().any(|(w, r)| allowed(w) && r[i] != 0)
                            })
                            .collect(),
                    );
                }
            }
        }
        if value(&g[2], ids) == 2
            && value(&g[3], ids) == 2
            && value(&g[4], ids) == 1
            && !ids.iter().any(|&i| (47..77).contains(&i))
        {
            let zr: Row = std::array::from_fn(|j| a.rows[&[13, 3, 1, 1, 1]][j] - 2 * g[1][j]);
            if value(&zr, ids) < 3 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&i| {
                            i >= 47 || zr[i] > 0 || g[2][i] != 0 || g[3][i] != 0 || g[4][i] != 0
                        })
                        .collect(),
                );
            }
        }
        if value(&g[1], ids) == 1
            && value(&g[2], ids) == 2
            && value(&g[3], ids) == 3
            && value(&g[4], ids) == 1
            && !ids.iter().any(|&i| (47..77).contains(&i))
            && value(&a.rows[&[13, 3, 1, 1, 1]], ids) == 5
            && value(&a.rows[&[13, 3, 3, 1, 1]], ids) == 6
            && value(&a.rows[&[13, 1, 1, 1, 1]], ids) + 1 <= 2 * value(&g[0], ids) + 2
        {
            let up = |w: &W| {
                w[0] >= 14
                    || *w == [13, 1, 1, 1, 1]
                    || *w == [13, 3, 1, 1, 1]
                    || *w == [13, 3, 3, 1, 1]
            };
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| a.rows.iter().any(|(w, r)| up(w) && r[j] != 0))
                    .collect(),
            );
        }
        let raw = |w: W| value(&a.rows[&w], ids);
        let g3n = raw([14, 2, 2, 2, 0]) - 2;
        let high3 = |w: &W| w[0] >= 14 || w[0] == 13 && w[1] == 3;
        if g3n > 0
            && raw([14, 0, 0, 0, 0]) >= 2
            && a.rows.iter().all(|(w, r)| {
                w[0] < 14
                    || *w == [14, 0, 0, 0, 0]
                    || *w == [14, 2, 2, 2, 0]
                    || *w == [14, 2, 0, 0, 0]
                    || value(r, ids) == value(r, &initial)
            })
            && raw([13, 3, 1, 1, 1]) == 3 + g3n + raw([14, 2, 0, 0, 0])
            && raw([13, 3, 3, 1, 1]) == 5 + g3n
            && raw([13, 3, 3, 3, 1]) == 2 + g3n
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| high3(w) && r[i] != 0))
                    .collect(),
            );
        }
        let b = raw([13, 1, 1, 1, 1]) + 1;
        if a.rows
            .iter()
            .filter(|(w, _)| w[0] >= 14)
            .all(|(_, r)| value(r, ids) == value(r, &initial))
            && b >= 5
            && ((raw([12, 2, 0, 0, 0]) <= b - 4
                && raw([12, 2, 2, 2, 2]) <= b
                && raw([12, 2, 2, 0, 0]) <= b + 1)
                || ((b >= 6 || raw([12, 2, 2, 2, 0]) <= 5) && raw([12, 2, 0, 0, 0]) <= 1)
                || ((raw([12, 2, 2, 0, 0]) <= b + 1 || raw([12, 2, 2, 2, 0]) <= 6)
                    && raw([12, 2, 2, 2, 2]) <= 5))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| {
                        a.rows.iter().any(|(w, r)| {
                            (w[0] >= 14
                                || matches!(
                                    *w,
                                    [13, 1, 1, 1, 1]
                                        | [12, 2, 0, 0, 0]
                                        | [12, 2, 2, 0, 0]
                                        | [12, 2, 2, 2, 2]
                                        | [12, 2, 2, 2, 0]
                                ))
                                && r[j] != 0
                        })
                    })
                    .collect(),
            );
        }
        let vecslot = [
            0, 6, 12, 12, 13, 14, 17, 17, 20, 21, 28, 29, 42, 43, 44, 44, 45, 77,
        ];
        let flt = |w: &W| w[0] >= 14 && *w != [14, 0, 0, 0, 0] || *w == [13, 3, 1, 1, 1];
        if value(&g[0], ids) <= 8
            && a.rows
                .iter()
                .filter(|(w, _)| flt(w))
                .all(|(_, r)| value(r, ids) == value(r, &vecslot))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| g[0][i] > 0 || a.rows.iter().any(|(w, r)| flt(w) && r[i] != 0))
                    .collect(),
            )
        }
        let both = |w: &W| w[0] >= 14 || w[0] == 13 && w[1] <= 3;
        let pair = [0, 0, 6, 9, 28, 29, 42, 43, 44, 44, 44, 45, 45, 77];
        if a.rows
            .iter()
            .filter(|(w, _)| both(w))
            .all(|(_, r)| value(r, ids) == value(r, &pair))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| both(w) && r[i] != 0))
                    .collect(),
            )
        }
        let adj = [0, 6, 9, 14, 28, 29, 42, 44, 44, 44, 45, 45, 77];
        let case = |w: &W| w[0] >= 14 || *w == [13, 1, 1, 1, 1] || *w == [13, 3, 1, 1, 1];
        if a.rows
            .iter()
            .filter(|(w, _)| case(w))
            .all(|(_, r)| value(r, ids) == value(r, &adj))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| case(w) && r[i] != 0))
                    .collect(),
            )
        }
        let old = [0, 6, 9, 14, 28, 29, 44, 44, 44, 45, 45, 77];
        let test = |w: &W| w[0] >= 14 || *w == [13, 1, 1, 1, 1] || *w == [13, 3, 1, 1, 1];
        if a.rows
            .iter()
            .filter(|(w, _)| test(w))
            .all(|(_, r)| value(r, ids) == value(r, &old))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| test(w) && r[i] != 0))
                    .collect(),
            )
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

        for d in [0] {
            let mut r = r.clone();
            let mut singlet = a.rows[&[12, 0, 0, 0, 0]];
            for i in 0..N {
                singlet[i] += a.rows[&[14, 2, 0, 0, 0]][i]
            }
            singlet[77] -= 1;
            if d == 0 {
                let mut raw = a.rows[&[12, 2, 2, 0, 0]];
                for j in 0..N {
                    raw[j] -= a.rows[&[14, 0, 0, 0, 0]][j];
                }
                raw[77] -= 3;
                r.push(raw);
                let mut v = a.rows[&[12, 2, 0, 0, 0]];
                v[77] -= 1;
                r.push(v);
                singlet = a.rows[&[12, 0, 0, 0, 0]];
                singlet[77] -= 1;
                r.push(singlet);
                let mut g2 = a.rows[&[12, 2, 2, 0, 0]];
                let seed = [77, 44, 44, 45, 29, 28];
                assert_eq!(value(&g2, &seed), 3);
                let w1: Vec<_> = a
                    .rows
                    .iter()
                    .filter(|(w, row)| w[0] == 14 && value(row, &seed) != 0)
                    .map(|(w, row)| (*w, value(row, &seed)))
                    .collect();
                println!("W1 {w1:?}");
                assert!(a
                    .rows
                    .iter()
                    .filter(|(w, _)| w[0] == 14)
                    .all(|(w, row)| row[..42].iter().all(|&v| v == 0)
                        && (row[42] == 0 || w[1..] == [0; 4])));
                for i in 0..N {
                    g2[i] -= a.rows[&[14, 0, 0, 0, 0]][i];
                }
                g2[77] -= 2;
                let penalty: i64 = 1 + (0..N).map(|i| (-g2[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in 43..77 {
                    g2[i] += penalty;
                }
                g2[77] -= 3 * penalty;
                println!("G2 waive price {penalty}");
                r.push(g2);
                let mut h = a.rows[&[12, 4, 0, 0, 0]];
                h[77] -= 4;
                let b = 1 + (0..N).map(|i| (-h[i]).max(0) * a.cap[i]).sum::<i64>();
                for j in 44..77 {
                    h[j] += b;
                }
                h[77] -= 3 * b;
                r.push(h);
            }
            if d == 1 {
                let mut rg = a.rows[&[12, 2, 2, 0, 0]];
                for i in 0..N {
                    rg[i] += a.rows[&[14, 2, 0, 0, 0]][i] + a.rows[&[14, 2, 2, 2, 0]][i]
                        - a.rows[&[14, 0, 0, 0, 0]][i];
                }
                rg[77] -= 5;
                let w = 1 + (0..N).map(|i| (-rg[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in 47..77 {
                    rg[i] += w;
                }
                r.push(rg);
            }
            let mut seen = Set::new();
            let mut sq = a.rows[&[12, 4, 4, 0, 0]];
            sq[77] -= 5 + d;
            for (w, row) in a.rows.iter().filter(|(w, _)| w[0] == 14 && w[1] > 2) {
                assert!(
                    row[0..47].iter().all(|&v| v == 0) && row[77] == 0 && row[104] == 0,
                    "{:?}",
                    w
                );
            }
            let penalty = 1 + (0..N).map(|i| (-sq[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                sq[i] += penalty;
            }
            r.push(sq);
            let mut sq = a.rows[&[12, 4, 4, 0, 0]];
            for i in 0..N {
                sq[i] -= a.rows[&[14, 2, 2, 0, 0]][i];
            }
            sq[77] -= 3;
            let penalty = 1 + (0..N).map(|i| (-sq[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                sq[i] += penalty;
            }
            r.push(sq);
            let mut hook = a.rows[&[12, 4, 2, 0, 0]];
            for i in 0..N {
                hook[i] += a.rows[&[14, 2, 2, 0, 0]][i];
            }
            {
                for i in 0..N {
                    hook[i] -= a.rows[&[14, 2, 0, 0, 0]][i];
                }
            }
            hook[77] -= 6 + 2 * d;
            let mut t = a.rows[&[12, 4, 0, 0, 0]];
            t[77] -= 4 + d;
            let w = 1 + (0..N).map(|i| (-t[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                t[i] += w;
            }
            r.push(t);
            let penalty = 1 + (0..N).map(|i| (-hook[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                hook[i] += penalty;
            }
            r.push(hook);
            if d == 0 {
                let mut spin = a.rows[&[13, 1, 1, 1, 1]];
                for j in 0..N {
                    spin[j] -= 2 * a.rows[&[14, 0, 0, 0, 0]][j];
                }
                spin[77] += 1;
                r.push(spin);
            }
            if d == 1 {
                let mut row = a.rows[&[12, 0, 0, 0, 0]];
                row[77] -= 1;
                r.push(row);
            }
            if d == 0 {
                let mut r0 = a.rows[&[14, 0, 0, 0, 0]];
                r0[77] -= 2;
                r.push(r0);
                let mut g3 = a.rows[&[12, 2, 2, 2, 0]];
                for i in 0..N {
                    g3[i] -= a.rows[&[14, 0, 0, 0, 0]][i];
                }
                g3[77] -= 3;
                r.push(g3);
                let mut j = a.rows[&[11, 5, 3, 3, 3]];
                for (w, row) in &a.rows {
                    if w[0] == 13 && w[1] >= 5 {
                        assert!(
                            row[..32].iter().all(|x| *x == 0)
                                && row[42..47].iter().all(|x| *x == 0)
                                && row[77] == 0,
                            "{w:?}"
                        );
                    }
                }
                for i in 0..N {
                    j[i] += a.rows[&[13, 3, 3, 3, 3]][i];
                }
                j[77] -= 4;
                let waive = 1 + (0..N).map(|i| (-j[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in (32..42).chain(47..77) {
                    j[i] += waive;
                }
                r.push(j);
            } else {
                let mut z0 = a.rows[&[13, 1, 1, 1, 1]];
                for i in 0..N {
                    z0[i] -= 2 * a.rows[&[14, 0, 0, 0, 0]][i];
                }
                r.push(z0);
                let mut one = a.rows[&[12, 0, 0, 0, 0]];
                for j in 0..N {
                    one[j] += a.rows[&[14, 2, 0, 0, 0]][j];
                }
                one[77] -= 1;
                r.push(one);
                for (w, c) in [([12, 2, 2, 0, 0], 3), ([12, 4, 0, 0, 0], 5)] {
                    let mut h = a.rows[&w];
                    h[77] -= c;
                    let b = 1 + (0..N).map(|i| (-h[i]).max(0) * a.cap[i]).sum::<i64>();
                    for j in 43..77 {
                        h[j] += b;
                    }
                    h[77] -= 3 * b;
                    r.push(h);
                }
            }
            assert_eq!(d, 0);
            let mut j = a.rows[&[12, 2, 2, 0, 0]];
            for i in 0..N {
                j[i] -= a.rows[&[13, 1, 1, 1, 1]][i];
                for k in 0..=4 {
                    let mut w = [14, 0, 0, 0, 0];
                    w[1..=k].fill(2);
                    if k == 1 || k == 3 {
                        j[i] += a.rows[&w][i];
                    }
                }
            }
            j[77] -= 4;
            let waive = 1 + (0..N).map(|i| (-j[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                j[i] += waive;
            }
            r.push(j);
            let mut four = a.rows[&[12, 2, 2, 2, 2]];
            for i in 0..N {
                four[i] += a.rows[&[14, 2, 2, 2, 0]][i] + a.rows[&[14, 2, 2, 2, 2]][i];
            }
            four[77] -= 8;
            let waive = 1 + (0..N).map(|i| (-four[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                four[i] += waive;
            }
            r.push(four);
            let mut cutoff = 65537;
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
                65537 - 21989 - 660 * d,
                &mut vec![77],
                &mut u,
            );
            let mut init = if d == 0 { vec![77] } else { vec![77, 104] };
            upper(
                &a,
                &z,
                42,
                77,
                65537 - 24992 - 5280 - 660 * d,
                &mut init,
                &mut v,
            );
            assert!(u.iter().all(|t| t.contains(&28) && t.contains(&29)));
            assert!(v
                .iter()
                .all(|t| t.iter().filter(|&&j| j == 44).count() >= 2 && t.contains(&45)));
            println!("{} V {u:?} G {v:?}", 15 + d);
            for l in &u {
                for h in &v {
                    let mut ids = h.clone();
                    ids.extend(l.iter().filter(|&&i| i != 77));
                    let p = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                    if p >= 65537 {
                        continue;
                    }

                    best(&a, &r, &mut ids, p, &mut cutoff, &mut seen, &mut answers);
                }
            }
            println!(
                "{} upper {} {} {:?}",
                15 + d,
                cutoff,
                seen.len(),
                answers.last()
            );
        }
    }
}
fn main() {
    check::run()
}
