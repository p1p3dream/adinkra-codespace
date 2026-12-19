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

    const CAP: i64 = 64061;
    fn dfs(
        a: &Table,
        rows: &[Row],
        d: &Row,
        base: &mut Vec<usize>,
        room: i64,
        h: usize,
        seen: &mut Set<Vec<usize>>,
    ) {
        let mut key = base.clone();
        key.sort_unstable();
        if !seen.insert(key.clone()) {
            return;
        }
        assert!(seen.len() < 100000);
        let legal = |j: usize| {
            (h >= 15 || h == 14 && j <= 43 || h == 13 && (j < 17 || j == 27))
                && d[j] < room
                && (key.iter().filter(|&&i| i == j).count() as i64) < a.cap[j]
        };
        let val = |r: &Row| key.iter().map(|&j| r[j]).sum::<i64>();
        // Before selecting a violated row, propagate the wall constraint and both axis obligations.
        let snap = [0, 0, 6, 7, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
        let mut best = None;
        let mut floor = 0;
        let mut used = [false; N];
        let mut bound = 0;
        let mut packs: Vec<(i64, Vec<usize>)> = Vec::new();
        let mut consider = |v: Vec<usize>| {
            packs.push((v.iter().map(|&j| d[j]).min().unwrap_or(CAP), v.clone()));
            let cost = v.iter().map(|&i| d[i]).min().unwrap_or(CAP);
            if v.iter().all(|&j| !used[j]) {
                bound += cost;
                for &j in &v {
                    used[j] = true;
                }
            }
            if cost > floor
                || cost == floor
                    && best
                        .as_ref()
                        .is_some_and(|b: &Vec<usize>| b.len() > v.len())
            {
                best = Some(v);
                floor = cost;
            }
        };
        if h == 16
            && a.rows
                .iter()
                .all(|(w, r)| w[0] < 14 || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
        {
            for (w, c) in [([12, 2, 0, 0, 0], -2), ([12, 2, 2, 2, 2], 3)] {
                let l: Row = std::array::from_fn(|i| {
                    a.rows[&w][i] + 2 * a.rows[&[12, 2, 2, 0, 0]][i]
                        - 4 * a.rows[&[13, 1, 1, 1, 1]][i]
                });
                if val(&l) < c {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| {
                                legal(i)
                                    && (l[i] > 0
                                        || a.rows.iter().any(|(w, r)| w[0] >= 14 && r[i] != 0))
                            })
                            .collect(),
                    );
                }
            }
        }
        if h == 16
            && a.rows.iter().all(|(w, r)| {
                w[0] < 14
                    || *w == [14, 0, 0, 0, 0]
                    || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>()
            })
        {
            for f in [[12, 2, 2, 0, 0], [12, 2, 2, 2, 0]] {
                let l: Row =
                    std::array::from_fn(|i| a.rows[&f][i] - 3 * a.rows[&[14, 0, 0, 0, 0]][i]);
                if val(&l) < 0 {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| {
                                legal(i)
                                    && (l[i] > 0
                                        || a.rows.iter().any(|(w, r)| {
                                            w[0] >= 14 && *w != [14, 0, 0, 0, 0] && r[i] != 0
                                        }))
                            })
                            .collect(),
                    );
                }
            }
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
        {
            for (w, f, amt) in [
                ([11, 3, 1, 1, 1], [12, 2, 0, 0, 0], 6),
                ([11, 3, 3, 1, 1], [12, 2, 2, 0, 0], 5),
            ] {
                let row: Row = std::array::from_fn(|j| {
                    a.rows[&w][j] - a.rows[&f][j] - a.rows[&[12, 2, 2, 2, 0]][j]
                });
                if val(&row) < amt {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&j| {
                                legal(j)
                                    && (row[j] > 0
                                        || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[j] != 0))
                            })
                            .collect(),
                    );
                }
            }
        }
        let fixed = |w: &W| w[0] >= 13 || *w == [12, 2, 2, 2, 0] || *w == [12, 2, 2, 2, 2];
        let vw = a.rows[&[11, 3, 3, 1, 1]];
        if a.rows
            .iter()
            .all(|(w, r)| !fixed(w) || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
        {
            let e = val(&a.rows[&[12, 2, 2, 0, 0]]) == 4;
            let z = val(&a.rows[&[12, 2, 0, 0, 0]]) == 1;
            let vz = &a.rows[&[11, 3, 1, 1, 1]];
            for (row, need, extra) in [
                (&vw, 12 + i64::from(e), [12, 2, 2, 0, 0]),
                (vz, 10 + i64::from(z), [12, 2, 0, 0, 0]),
            ] {
                if val(row) < need {
                    let changes = |i: usize| {
                        row[i] > 0
                            || a.rows[&extra][i] != 0
                            || a.rows.iter().any(|(w, r)| fixed(w) && r[i] != 0)
                    };
                    consider((0..77).rev().filter(|&i| legal(i) && changes(i)).collect());
                }
            }
        }
        for (w, t) in a.pf.iter().rev() {
            let c = a.rows.get(w).unwrap_or(&[0; N]);
            if w[4] == 0 || val(c) != 0 {
                continue;
            }
            let s = val(t).signum();
            if s != 0 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (c[i] > 0 || t[i].signum() == -s))
                        .collect(),
                )
            }
        }
        for r in rows.iter().rev() {
            if val(r) < 0 {
                consider((0..77).rev().filter(|&i| legal(i) && r[i] > 0).collect());
            }
        }
        if h == 16
            && !key
                .iter()
                .any(|&j| (43..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            for (w, c) in [([12, 2, 2, 0, 0], 3), ([12, 4, 0, 0, 0], 5)] {
                let r = &a.rows[&w];
                if val(r) < c {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (r[i] > 0 || i >= 43))
                            .collect(),
                    );
                }
            }
        }
        if h == 15
            && !key
                .iter()
                .any(|&j| (44..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            let v = &a.rows[&[12, 4, 0, 0, 0]];
            if val(v) < 4 {
                consider(
                    (0..77)
                        .filter(|&i| legal(i) && (v[i] > 0 || i >= 44))
                        .collect(),
                )
            }
        }
        if h == 15
            && !key
                .iter()
                .any(|&j| (43..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            let h1 = &a.rows[&[12, 4, 0, 0, 0]];
            if val(h1) < 4 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (h1[i] > 0 || i >= 43))
                        .collect(),
                );
            }
            let r = &a.rows[&[12, 2, 2, 0, 0]];
            if val(r) < 2 + val(&a.rows[&[14, 0, 0, 0, 0]]) {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (r[i] > a.rows[&[14, 0, 0, 0, 0]][i] || i >= 43))
                        .collect(),
                )
            }
        }
        if h == 13 {
            let mut e = [0; N];
            for i in 12..27 {
                e[i] = a.rows[&[12, 2, 2, 0, 0]][i] + a.rows[&[12, 2, 2, 2, 0]][i];
            }
            if val(&e) < 0 {
                consider((0..77).rev().filter(|&i| legal(i) && e[i] > 0).collect());
            }
        }
        if h >= 15 && !key.iter().any(|&j| (47..77).contains(&j)) {
            if h == 16 {
                let mut rg = a.rows[&[12, 2, 2, 0, 0]];
                for i in 0..N {
                    rg[i] += a.rows[&[14, 2, 0, 0, 0]][i] + a.rows[&[14, 2, 2, 2, 0]][i]
                        - a.rows[&[14, 0, 0, 0, 0]][i];
                }
                if val(&rg) < 5 {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (rg[i] > 0 || i >= 47))
                            .collect(),
                    )
                }
            }
            if h == 16 {
                let mut h4 = a.rows[&[12, 4, 2, 2, 2]];
                for i in 0..N {
                    h4[i] += a.rows[&[14, 2, 2, 2, 2]][i];
                }
                if val(&h4) < 9 {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (h4[i] > 0 || i >= 47))
                            .collect(),
                    );
                }
            }
            let mut price = a.rows[&[12, 4, 2, 0, 0]];
            for j in 0..N {
                price[j] += a.rows[&[14, 2, 2, 0, 0]][j];
                price[j] -= a.rows[&[14, 2, 0, 0, 0]][j];
            }
            for (r, c) in [
                (price, 2 * (h as i64 - 12)),
                (a.rows[&[12, 4, 0, 0, 0]], h as i64 - 11),
            ] {
                if val(&r) < c {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (r[i] > 0 || i >= 47))
                            .collect(),
                    )
                }
            }
        }
        if h >= 15 && !key.iter().any(|&j| (47..77).contains(&j)) {
            let sq = a.rows[&[12, 4, 4, 0, 0]];
            let mut g = sq;
            for j in 0..N {
                g[j] -= a.rows[&[14, 2, 2, 0, 0]][j];
            }
            if val(&g) < 3 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (g[i] > 0 || i >= 47))
                        .collect(),
                );
            }
            if val(&sq) < h as i64 - 10 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (sq[i] > 0 || i >= 47))
                        .collect(),
                );
            }
        }
        if key.iter().collect::<Set<_>>().len() < 8 {
            consider(
                (0..77)
                    .rev()
                    .filter(|&i| legal(i) && !key.contains(&i))
                    .collect(),
            )
        }
        if best.is_none() && h == 16 {
            let base0 = [
                0, 0, 0, 4, 6, 12, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
            ];
            let fixed = |w: &W| w[0] >= 12 || *w == [11, 1, 1, 1, 1];
            let sing = |i: usize| {
                a.rows[&[10, 0, 0, 0, 0]][i]
                    + a.rows[&[12, 2, 0, 0, 0]][i]
                    + a.rows[&[14, 0, 0, 0, 0]][i]
                    + a.rows[&[14, 4, 0, 0, 0]][i]
            };
            if a.rows
                .iter()
                .all(|(w, r)| !fixed(w) || val(r) == base0.iter().map(|&i| r[i]).sum::<i64>())
                && key.iter().map(|&i| sing(i)).sum::<i64>() < 3
            {
                let branch = (0..77)
                    .rev()
                    .filter(|&i| {
                        legal(i)
                            && (sing(i) > 0 || a.rows.iter().any(|(w, r)| fixed(w) && r[i] != 0))
                    })
                    .collect::<Vec<_>>();
                println!("depth6 {key:?} branches {branch:?}");
                best = Some(branch);
            }
        }
        if best.is_none() && h == 16 {
            let snap = [0, 0, 6, 7, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
            let fixed = |w: &W| w[0] >= 13 || *w == [12, 2, 2, 2, 0] || *w == [12, 2, 2, 2, 2];
            let vw = a.rows[&[11, 3, 3, 1, 1]];
            if val(&vw) < 12
                && a.rows
                    .iter()
                    .all(|(w, r)| !fixed(w) || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
            {
                let mut ways = vec![];
                for j in (0..77).rev() {
                    if legal(j) && (vw[j] > 0 || a.rows.iter().any(|(w, r)| fixed(w) && r[j] != 0))
                    {
                        ways.push(j)
                    }
                }
                println!("wall {key:?} branches {ways:?}");
                best = Some(ways)
            }
        }
        if best.is_none() && h == 16 {
            let snap = [0, 0, 6, 7, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
            let fixed = |w: &W| w[0] >= 14;
            let x = a.rows[&[12, 2, 2, 0, 0]];
            let y = a.rows[&[13, 1, 1, 1, 1]];
            if val(&x) <= val(&y)
                && a.rows
                    .iter()
                    .all(|(w, r)| !fixed(w) || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
            {
                let mut ways = vec![];
                for j in (0..77).rev() {
                    if legal(j)
                        && (x[j] > y[j] || a.rows.iter().any(|(w, r)| fixed(w) && r[j] != 0))
                    {
                        ways.push(j)
                    }
                }
                println!("s10 {key:?} branches {ways:?}");
                best = Some(ways)
            }
        }
        if h == 16 && best.is_none() {
            let scalar = a.rows[&[14, 0, 0, 0, 0]];
            if val(&scalar) < 1 {
                best = Some(
                    (0..77)
                        .rev()
                        .filter(|&j| legal(j) && scalar[j] > 0)
                        .collect(),
                )
            }
            for (spare, test, threshold) in [
                ([14, 2, 0, 0, 0], [13, 3, 1, 1, 1], 6),
                ([14, 0, 0, 0, 0], [12, 2, 2, 0, 0], 5),
            ] {
                let snap = [0, 0, 6, 7, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
                let row = a.rows[&test];
                if val(&row) < threshold
                    && a.rows.iter().all(|(w, r)| {
                        w[0] < 14
                            || val(r)
                                == snap.iter().map(|&j| r[j]).sum::<i64>() + i64::from(*w == spare)
                    })
                {
                    best = Some(
                        (0..77)
                            .rev()
                            .filter(|&j| {
                                legal(j)
                                    && (row[j] > 0
                                        || a.rows.iter().any(|(w, r)| w[0] >= 14 && r[j] != 0))
                            })
                            .collect(),
                    );
                }
            }
        }
        packs.sort_by_key(|(c, v)| (-*c, v.len()));
        let mut cover = [false; N];
        let mut pay = 0;
        for (c, v) in packs {
            if v.iter().all(|&j| !cover[j]) {
                for j in v {
                    cover[j] = true;
                }
                pay += c;
            }
        }
        if pay >= room || bound >= room {
            return;
        }
        if best.is_none() {
            let c = |w: W| val(&a.rows[&w]);
            let g = |h, mut j: usize| {
                let mut w = [h, 0, 0, 0, 0];
                while j > 0 {
                    w[j] = 2;
                    j -= 1;
                }
                c(w)
            };
            let s = |h, j: usize| {
                let mut w = [h, 1, 1, 1, 1];
                w[1..=j].fill(3);
                c(w)
            };
            let mut cut = false;
            if h == 16 {
                let mut matched = true;
                let refg = [
                    0, 0, 0, 2, 6, 9, 12, 28, 29, 42, 44, 44, 44, 45, 45, 77, 104,
                ];
                for (w, r) in &a.rows {
                    if (w[0] >= 14 && *w != [14, 0, 0, 0, 0] || w[0] == 13 && w[1] == 3)
                        && val(r) != refg.iter().map(|&i| r[i]).sum::<i64>()
                    {
                        matched = false;
                        break;
                    }
                }
                if matched {
                    best = Some(
                        (0..77)
                            .rev()
                            .filter(|&j| {
                                legal(j)
                                    && a.rows.iter().any(|(w, r)| {
                                        (w[0] >= 14 && *w != [14, 0, 0, 0, 0]
                                            || w[0] == 13 && w[1] == 3)
                                            && r[j] != 0
                                    })
                            })
                            .collect(),
                    );
                }
                if (1..=7).contains(&g(14, 0))
                    && g(14, 1) == 1
                    && g(14, 2) == 3
                    && g(14, 3) == 3
                    && g(14, 4) == 1
                    && !key.iter().any(|&i| (47..77).contains(&i))
                    && s(13, 1) < 6
                {
                    best = Some(
                        (0..77)
                            .rev()
                            .filter(|&j| legal(j) && (j >= 42 || a.rows[&[13, 3, 1, 1, 1]][j] > 0))
                            .collect(),
                    );
                }
            }
            if h == 15 && !key.iter().any(|&i| (47..77).contains(&i)) {
                let u: [i64; 5] = std::array::from_fn(|i| g(14, i));
                let b = s(13, 0) + 1;
                let z = s(13, 1) + 1;
                let actual = g(12, 4) + u[3] + u[4];
                cut = (u[1..] == [1, 2, 3, 1] && b <= 2 * u[0] + 2 && z == 6 && s(13, 2) == 6)
                    || (u[2..] == [2, 2, 1] && z < 4 + 2 * u[1])
                    || g(12, 2) + u[1] + u[3] < 3 + b
                    || actual < 8
                    || u == [2, 0, 2, 3, 1] && b == 5 && z == 5
                    || u == [3, 0, 2, 3, 1] && b == 6 && z == 5
                    || u[0] <= 8 && u == [u[0], 1, 2, 2, 1] && z == 5;
                if u == [u[0], 0, 2, 2, 1] && b == 2 * u[0] {
                    cut |= actual < 6 + u[0] || g(12, 2) < 2 * u[0] + 1;
                }
            }
            if h == 16 {
                let snap = [0, 0, 6, 7, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
                if a.rows
                    .iter()
                    .all(|(w, r)| w[0] < 14 || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
                    && g(12, 1) + 2 * (g(12, 2) - 3) < 4 * (s(13, 0) - 2)
                {
                    best = Some(
                        (0..77)
                            .rev()
                            .filter(|&j| {
                                legal(j)
                                    && (a.rows.iter().any(|(w, r)| w[0] >= 14 && r[j] != 0)
                                        || a.rows[&[12, 2, 0, 0, 0]][j]
                                            + 2 * a.rows[&[12, 2, 2, 0, 0]][j]
                                            > 4 * a.rows[&[13, 1, 1, 1, 1]][j])
                            })
                            .collect(),
                    );
                }
                if a.rows
                    .iter()
                    .all(|(w, r)| w[0] < 13 || val(r) == snap.iter().map(|&i| r[i]).sum::<i64>())
                {
                    cut = s(11, 1) < 6 + g(12, 1) + g(12, 3)
                        || s(11, 2) < 5 + g(12, 2) + g(12, 3)
                        || s(11, 0) < 2 * g(12, 0)
                        || (g(12, 4) >= 6 && s(11, 2) < 12 && s(11, 4) < 10);
                    if g(12, 3) == 4 && g(12, 4) == 5 {
                        cut |= s(11, 1) < 10
                            || g(12, 2) == 4 && s(11, 2) == 12
                            || g(12, 1) == 1 && s(11, 1) == 10;
                    }
                }
            }
            if cut {
                best = Some(
                    (0..77)
                        .rev()
                        .filter(|&i| {
                            legal(i)
                                && a.rows.iter().any(|(w, r)| {
                                    w[0] >= if h == 15 { 12 } else { 11 } && r[i] != 0
                                })
                        })
                        .collect(),
                );
            }
        }
        if best.is_none() {
            println!("remaining h{h} {} {key:?}", CAP - room);
            return;
        }
        for j in best.unwrap() {
            base.push(j);
            dfs(a, rows, d, base, room - d[j], h, seen);
            base.pop();
        }
    }
    pub fn run() {
        let mut a = data();
        for (j, line) in include_str!("ten_integer.log")
            .lines()
            .filter(|l| l.starts_with("even "))
            .enumerate()
        {
            let b = nums(line);
            assert_eq!(label(&b), a.keys[j]);
            for r in b[5..].chunks(6) {
                assert!(r[4] > 0 && r[4] % 2 == 0);
                a.pf.entry(label(r)).or_insert([0; N])[j] = r[5];
            }
        }
        assert_eq!(a.pf.len(), 542);
        let d: Row = std::array::from_fn(|j| dim(a.keys[j]));
        for h in [16] {
            let mut ids = vec![77, 45, 44, 44, 29, 28];
            let mut rows = constraints(&a);
            let mut y = a.rows[&[11, 5, 3, 3, 3]];
            for i in 0..N {
                y[i] += a.rows[&[13, 3, 3, 3, 3]][i];
            }
            y[77] -= 4;
            let waive = 1 + (0..N).map(|i| (-y[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in (32..42).chain(47..77) {
                y[i] += waive;
            }
            rows.push(y);
            if h == 15 {
                let mut test = [0; N];
                for i in 0..N {
                    let g = |k: usize| {
                        let mut w = [14, 0, 0, 0, 0];
                        w[1..=k].fill(2);
                        a.rows[&w][i]
                    };
                    let upper = a.rows[&[12, 2, 2, 0, 0]][i] + g(1) + g(3);
                    let spare = 0;
                    test[i] = upper + spare - a.rows[&[13, 1, 1, 1, 1]][i] - 4 * i64::from(i == 77);
                }
                let delta = 1 + (0..N).map(|i| (-test[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in 47..77 {
                    test[i] += delta;
                }
                rows.push(test);
                let mut three = a.rows[&[12, 2, 2, 2, 0]];
                for (j, e) in three.iter_mut().enumerate() {
                    *e -= a.rows[&[14, 0, 0, 0, 0]][j];
                }
                three[77] -= 3;
                rows.push(three);
                let mut r = a.rows[&[13, 1, 1, 1, 1]];
                for i in 0..N {
                    r[i] -= 2 * a.rows[&[14, 0, 0, 0, 0]][i];
                }
                r[77] += 1;
                rows.push(r);
            }
            if h == 16 {
                ids.push(104);
                for (w, pairs, amt) in [
                    ([11, 3, 3, 3, 3], vec![4, 3], 10),
                    ([11, 3, 3, 1, 1], vec![1, 2, 3], 23),
                ] {
                    let mut r = a.rows[&w];
                    r[104] -= amt;
                    for k in pairs {
                        let mut t = [13, 1, 1, 1, 1];
                        t[1..=k].fill(3);
                        for j in 0..N {
                            r[j] += a.rows[&t][j];
                        }
                    }
                    let waive = 1 + (0..N).map(|i| (-r[i]).max(0) * a.cap[i]).sum::<i64>();
                    for i in (32..42).chain(47..77) {
                        r[i] += waive;
                    }
                    rows.push(r);
                }
                let mut spin = [0; N];
                for j in 0..N {
                    let raw = |w: W| a.rows[&w][j];
                    let t = i64::from(j == 77);
                    let sw = raw([11, 1, 1, 1, 1])
                        + raw([13, 1, 1, 1, 1])
                        + raw([13, 3, 1, 1, 1])
                        + 2 * t;
                    let b = raw([13, 1, 1, 1, 1]) + 2 * t;
                    let sc = raw([12, 0, 0, 0, 0]) + raw([14, 2, 0, 0, 0]) + t;
                    let p = raw([14, 2, 2, 0, 0]) + raw([14, 2, 2, 2, 0]);
                    spin[j] = sw - 9 * t - 2 * (sc - 2 * (p + b - 8 * t) + 2 * t);
                }
                let waive = 1 + (0..N).map(|i| (-spin[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in 47..77 {
                    spin[i] += waive;
                }
                rows.push(spin);
                let mut s6 = a.rows[&[10, 0, 0, 0, 0]];
                for i in 0..N {
                    s6[i] += a.rows[&[12, 2, 0, 0, 0]][i]
                        + a.rows[&[14, 0, 0, 0, 0]][i]
                        + a.rows[&[14, 4, 0, 0, 0]][i];
                }
                s6[77] -= 2;
                rows.push(s6);
                let mut one = a.rows[&[12, 0, 0, 0, 0]];
                one[77] -= 1;
                rows.push(one);
                let mut row = a.rows[&[13, 1, 1, 1, 1]];
                for (j, x) in row.iter_mut().enumerate() {
                    *x -= 2 * a.rows[&[14, 0, 0, 0, 0]][j];
                }
                rows.push(row)
            } else {
                let mut g2 = a.rows[&[12, 2, 2, 0, 0]];
                for j in 0..N {
                    g2[j] -= a.rows[&[14, 0, 0, 0, 0]][j];
                }
                g2[77] -= 3;
                rows.push(g2);
                let mut one = a.rows[&[12, 2, 0, 0, 0]];
                one[77] -= 1;
                rows.push(one);
                let mut g = a.rows[&[14, 0, 0, 0, 0]];
                g[77] -= 2;
                rows.push(g);
                let mut s = a.rows[&[12, 0, 0, 0, 0]];
                s[77] -= 1;
                rows.push(s);
            }
            let room = CAP - ids.iter().map(|&i| d[i]).sum::<i64>();
            let mut seen = Set::new();
            dfs(&a, &rows, &d, &mut ids, room, h, &mut seen);
            println!("m{h} base {ids:?} room {room} nodes {}", seen.len());
        }
    }
}
fn main() {
    audit::run()
}
