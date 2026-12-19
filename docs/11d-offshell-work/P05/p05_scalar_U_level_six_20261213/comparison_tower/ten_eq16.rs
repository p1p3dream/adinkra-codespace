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
        let scope65503 = |w: &W| w[0] >= 11 || *w == [10, 2, 2, 0, 0];
        let raw65503 = [
            0, 2, 2, 2, 5, 8, 11, 16, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
        ];
        if a.rows
            .iter()
            .all(|(w, r)| !scope65503(w) || value(r, ids) == value(r, &raw65503))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| scope65503(w) && r[i] != 0))
                    .collect(),
            );
        }
        let scope65394 = |w: &W| w[0] >= 9;
        let raw65394 = [
            0, 0, 2, 4, 8, 11, 16, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
        ];
        if a.rows
            .iter()
            .all(|(w, r)| !scope65394(w) || value(r, ids) == value(r, &raw65394))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| scope65394(w) && r[i] != 0))
                    .collect(),
            );
        }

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
        // Extra W6 requirement at simultaneous equality.
        let coeff = |w: W| a.rows[&w];
        let combine = |pairs: &[(W, i64)]| -> Row {
            std::array::from_fn(|i| pairs.iter().map(|(w, k)| coeff(*w)[i] * k).sum())
        };
        let mut wall = vec![];
        let mut base = vec![];
        let mut cond = vec![];
        for (w, r) in &a.rows {
            if w[0] >= 12 {
                let t = match *w {
                    [16, 0, 0, 0, 0] => 1,
                    [15, 1, 1, 1, 1] => 2,
                    [14, 0, 0, 0, 0] => 1,
                    [14, 2, 2, 0, 0] | [14, 2, 2, 2, 0] => 3,
                    [14, 2, 2, 2, 2] => 1,
                    [13, 1, 1, 1, 1] | [13, 3, 3, 3, 1] => 2,
                    [13, 3, 1, 1, 1] => 4,
                    [13, 3, 3, 1, 1] => 6,
                    [12, 0, 0, 0, 0] => 2,
                    [12, 2, 2, 0, 0] => 3,
                    [12, 2, 2, 2, 0] => 4,
                    [12, 2, 2, 2, 2] => 5,
                    _ => 0,
                };
                if w[0] >= 13 || w[1] <= 2 {
                    cond.push((*r, t));
                    if w[0] >= 14 {
                        base.push((*r, t));
                    }
                    if w[0] >= 13 || *w == [12, 2, 2, 2, 0] || *w == [12, 2, 2, 2, 2] {
                        wall.push((*r, t));
                    }
                }
            }
        }
        cond.push((coeff([11, 1, 1, 1, 1]), 3));
        let sing = combine(&[
            ([10, 0, 0, 0, 0], 1),
            ([12, 2, 0, 0, 0], 1),
            ([14, 0, 0, 0, 0], 1),
            ([14, 4, 0, 0, 0], 1),
        ]);
        if value(&sing, ids) < 2 {
            repairs.push(opts.iter().copied().filter(|&j| sing[j] > 0).collect());
        }
        if repairs.is_empty()
            && cond.iter().all(|(r, t)| value(r, ids) == *t)
            && value(&sing, ids) < 3
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| sing[j] > 0 || cond.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        // W5(Z)<=23 leaves no way to lift any scalar spare at W4 against exactly two W6 scalars.
        let zscope = |w: &W| {
            w[0] >= 13
                || w[0] == 12 && w[1] <= 2
                || *w == [11, 3, 1, 1, 1]
                || *w == [10, 0, 0, 0, 0]
        };
        if value(&sing, ids) == 2
            && value(&coeff([11, 3, 1, 1, 1]), ids) <= 9
            && (value(&coeff([12, 0, 0, 0, 0]), ids) >= 2
                || value(&coeff([12, 2, 2, 2, 2]), ids) >= 6)
            && a.rows.iter().all(|(w, r)| {
                !zscope(w)
                    || w[0] < 12
                    || *w == [12, 0, 0, 0, 0]
                    || *w == [12, 2, 2, 2, 2]
                    || value(r, ids)
                        == value(
                            r,
                            &[
                                0, 0, 1, 2, 2, 2, 3, 11, 12, 16, 17, 17, 20, 21, 28, 29, 44, 44,
                                45, 77, 104,
                            ],
                        )
            })
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| zscope(w) && r[i] != 0))
                    .collect(),
            );
        }
        let ex = [14, 0, 0, 0, 0];
        if base
            .iter()
            .all(|(r, t)| *r == coeff(ex) || value(r, ids) == *t)
        {
            for j in [2, 3] {
                let mut w = [12, 0, 0, 0, 0];
                w[1..=j].fill(2);
                let r = combine(&[(w, 1), (ex, -3)]);
                if value(&r, ids) < 0 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&i| {
                                r[i] > 0 || base.iter().any(|(q, _)| *q != coeff(ex) && q[i] != 0)
                            })
                            .collect(),
                    );
                }
            }
        }
        let e0 = value(&coeff(ex), ids) - 1;
        let e1 = value(&coeff([14, 2, 0, 0, 0]), ids);
        if (0..=6).contains(&e0)
            && e1 == 1
            && a.rows
                .iter()
                .filter(|(w, _)| w[0] >= 14 && **w != ex && **w != [14, 2, 0, 0, 0])
                .all(|(w, r)| {
                    value(r, ids)
                        == value(
                            r,
                            &[
                                0, 0, 2, 6, 12, 17, 17, 20, 21, 27, 28, 29, 44, 44, 45, 77, 104,
                            ],
                        )
                })
        {
            let zz = coeff([13, 3, 1, 1, 1]);
            if value(&zz, ids) < 6 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&j| zz[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                        .collect(),
                );
            }
        }
        // Every spare vector needs a Z on each side even with spectator scalars.
        let fourteen = |w: &W| w[0] >= 14 && *w != ex && *w != [14, 2, 0, 0, 0];
        let vtwo = combine(&[([13, 3, 1, 1, 1], 1), ([14, 2, 0, 0, 0], -2)]);
        if e0 >= 0
            && e1 > 0
            && value(&vtwo, ids) < 4
            && a.rows.iter().all(|(w, r)| {
                !fourteen(w)
                    || value(r, ids)
                        == value(
                            r,
                            &[
                                0, 0, 1, 2, 2, 2, 3, 11, 12, 16, 17, 17, 20, 21, 28, 29, 44, 44,
                                45, 77, 104,
                            ],
                        )
            })
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| vtwo[i] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 14 && r[i] != 0))
                    .collect(),
            );
        }
        let sg = [
            0, 0, 0, 2, 6, 9, 12, 28, 29, 42, 44, 44, 44, 45, 45, 77, 104,
        ];
        let level = |w: &W| (w[0] >= 14 && *w != [14, 0, 0, 0, 0]) || w[0] == 13 && w[1] == 3;
        if a.rows
            .iter()
            .filter(|(w, _)| level(w))
            .all(|(w, r)| value(r, ids) == value(r, &sg))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| a.rows.iter().any(|(w, r)| level(w) && r[j] != 0))
                    .collect(),
            );
        }
        // Tight Z,W,V3 cannot accommodate any spare three-forms, even with spectator vectors.
        let triple = |w: &W| w[0] >= 14 || w[0] == 13 && w[1] == 3;
        let n = value(&coeff([14, 2, 2, 2, 0]), ids) - 3;
        let shapes = [
            [14, 0, 0, 0, 0],
            [14, 2, 0, 0, 0],
            [14, 2, 2, 2, 0],
            [13, 3, 1, 1, 1],
            [13, 3, 3, 1, 1],
            [13, 3, 3, 3, 1],
        ];
        if n > 0
            && e0 >= 0
            && e1 >= 0
            && value(&coeff(shapes[3]), ids) == 4 + n + e1
            && value(&coeff(shapes[4]), ids) == 6 + n
            && value(&coeff(shapes[5]), ids) == 2 + n
            && a.rows
                .iter()
                .all(|(w, r)| !triple(w) || shapes.contains(w) || value(r, ids) == value(r, &sg))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| a.rows.iter().any(|(w, r)| triple(w) && r[j] != 0))
                    .collect(),
            );
        }
        let snap2 = [
            0, 0, 0, 2, 2, 6, 12, 12, 17, 17, 20, 21, 27, 28, 29, 42, 44, 44, 45, 77, 104,
        ];
        let gg = coeff([12, 2, 2, 0, 0]);
        if value(&gg, ids) < 5 && base.iter().all(|(r, _)| value(r, ids) == value(r, &snap2)) {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| gg[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        let vz = coeff([13, 3, 1, 1, 1]);
        let snap = [
            0, 0, 2, 6, 12, 12, 17, 17, 20, 21, 28, 29, 42, 43, 44, 44, 45, 77, 104,
        ];
        if value(&vz, ids) < 6 && base.iter().all(|(r, _)| value(r, ids) == value(r, &snap)) {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| vz[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        let s10 = combine(&[([12, 2, 2, 0, 0], 1), ([13, 1, 1, 1, 1], -1)]);
        if value(&s10, ids) < 1 && base.iter().all(|(r, t)| value(r, ids) == *t) {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| s10[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        // Extra S lines of W3, projected onto first spare forms G1,G2.
        let spinprice = combine(&[
            ([12, 2, 0, 0, 0], 1),
            ([12, 2, 2, 0, 0], 2),
            ([13, 1, 1, 1, 1], -4),
        ]);
        if base.iter().all(|(r, t)| value(r, ids) == *t) && value(&spinprice, ids) < -2 {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| spinprice[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        let vv = coeff([11, 3, 3, 3, 3]);
        let vww = coeff([11, 3, 3, 1, 1]);
        let g4 = coeff([12, 2, 2, 2, 2]);
        if wall
            .iter()
            .all(|(r, t)| value(r, ids) == *t || r == &coeff([12, 2, 2, 2, 0]) || r == &g4)
            && value(&g4, ids) >= 6
            && value(&vww, ids) < 12
            && value(&vv, ids) < 10
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| {
                        vww[j] > 0 || vv[j] > 0 || g4[j] < 0 || wall.iter().any(|(r, _)| r[j] != 0)
                    })
                    .collect(),
            );
        }
        let spin4 = combine(&[
            ([12, 2, 2, 2, 2], 1),
            ([12, 2, 2, 0, 0], 2),
            ([13, 1, 1, 1, 1], -4),
        ]);
        if base.iter().all(|(r, t)| value(r, ids) == *t) && value(&spin4, ids) < 3 {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| spin4[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
        {
            for (node, form, c) in [
                ([11, 3, 1, 1, 1], [12, 2, 0, 0, 0], 6),
                ([11, 3, 1, 1, 1], [12, 2, 2, 0, 0], 3),
                ([11, 3, 3, 1, 1], [12, 2, 2, 0, 0], 5),
            ] {
                let multi = combine(&[(node, 1), (form, -1), ([12, 2, 2, 2, 0], -1)]);
                if value(&multi, ids) < c {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&i| {
                                multi[i] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[i] != 0)
                            })
                            .collect(),
                    );
                }
            }
        }
        let sz5 = combine(&[
            ([11, 1, 1, 1, 1], 1),
            ([11, 3, 1, 1, 1], 1),
            ([12, 0, 0, 0, 0], -2),
            ([12, 2, 0, 0, 0], -1),
            ([12, 2, 2, 2, 0], -2),
        ]);
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&sz5, ids) < 3
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| sz5[i] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[i] != 0))
                    .collect(),
            );
        }
        let pureprice = combine(&[([11, 3, 1, 1, 1], 1), ([12, 2, 2, 2, 2], -1)]);
        let allprice = combine(&[
            ([11, 3, 1, 1, 1], 1),
            ([12, 2, 2, 2, 2], -1),
            ([12, 2, 2, 2, 0], -1),
            ([12, 2, 2, 0, 0], -1),
            ([12, 2, 0, 0, 0], -1),
        ]);
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
        {
            for (cut, cap) in [(pureprice, 4), (allprice, -3)] {
                if value(&cut, ids) < cap {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&i| {
                                cut[i] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[i] != 0)
                            })
                            .collect(),
                    );
                }
            }
        }
        let tri35 = combine(&[
            ([11, 1, 1, 1, 1], 1),
            ([11, 3, 1, 1, 1], 2),
            ([11, 3, 3, 1, 1], 1),
            ([12, 0, 0, 0, 0], -1),
            ([12, 2, 0, 0, 0], -2),
            ([12, 2, 2, 2, 0], -5),
        ]);
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5
            && value(&tri35, ids) < 15
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| {
                        tri35[i] > 0
                            || a.rows
                                .iter()
                                .any(|(w, r)| (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[i] != 0)
                    })
                    .collect(),
            );
        }
        let plus = combine(&[
            ([11, 3, 1, 1, 1], 1),
            ([12, 2, 0, 0, 0], -1),
            ([12, 2, 2, 2, 0], -1),
        ]);
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&coeff([12, 2, 2, 2, 2]), ids) >= 6
            && value(&plus, ids) < 7
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| {
                        plus[i] > 0
                            || a.rows
                                .iter()
                                .any(|(w, r)| (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[i] != 0)
                    })
                    .collect(),
            );
        }
        if value(&coeff([12, 2, 2, 2, 0]), ids) == 3
            && a.rows
                .iter()
                .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
        {
            for i in 0..=1 {
                let row = combine(&[
                    ([11, 1, 1, 1, 1], 1),
                    ([11, 3, 1, 1, 1], 1),
                    ([11, 3, 3, 1, 1], i),
                    ([12, 0, 0, 0, 0], -2),
                    ([12, 2, 2, 0, 0], -2 - i),
                    ([12, 2, 2, 2, 0], -1),
                    ([12, 2, 2, 2, 2], -1),
                ]);
                if value(&row, ids) < -6 + 9 * i as i128 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| {
                                row[j] > 0
                                    || a.rows.iter().any(|(w, r)| {
                                        (w[0] >= 13 || *w == [12, 2, 2, 2, 0]) && r[j] != 0
                                    })
                            })
                            .collect(),
                    );
                }
            }
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5
        {
            for i in [0] {
                let row = combine(&[
                    ([11, 1, 1, 1, 1], 1),
                    ([11, 3, 1, 1, 1], 3),
                    ([12, 0, 0, 0, 0], -2),
                    ([12, 2, 0, 0, 0], -5 + i),
                    ([12, 2, 2, 0, 0], -1 - i),
                    ([12, 2, 2, 2, 0], -4),
                ]);
                if value(&row, ids) < 12 - 3 * i as i128 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| {
                                row[j] > 0
                                    || a.rows.iter().any(|(w, r)| {
                                        (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[j] != 0
                                    })
                            })
                            .collect(),
                    );
                }
            }
        }
        if base.iter().all(|(r, t)| value(r, ids) == *t) {
            for (node, c) in [([12, 2, 0, 0, 0], -2), ([12, 2, 2, 2, 2], 3)] {
                let row = combine(&[(node, 1), ([13, 1, 1, 1, 1], -1)]);
                if value(&row, ids) < c {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| row[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                            .collect(),
                    );
                }
            }
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5
        {
            let row = combine(&[
                ([11, 3, 1, 1, 1], 1),
                ([11, 3, 3, 1, 1], 1),
                ([12, 2, 0, 0, 0], -1),
                ([12, 2, 2, 2, 0], -3),
            ]);
            if value(&row, ids) < 11 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&j| {
                            row[j] > 0
                                || a.rows.iter().any(|(w, r)| {
                                    (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[j] != 0
                                })
                        })
                        .collect(),
                );
            }
        }
        let scope = |w: &W| w[0] >= 13 || *w == [12, 2, 0, 0, 0] || *w == [12, 2, 2, 2, 2];
        let b = value(&coeff([13, 1, 1, 1, 1]), ids) - 2;
        if b > 0
            && value(&sing, ids) < 3
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5 + b
            && a.rows.iter().all(|(w, r)| {
                w[0] < 13
                    || *w == [13, 1, 1, 1, 1]
                    || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t)
            })
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| sing[j] > 0 || a.rows.iter().any(|(w, r)| scope(w) && r[j] != 0))
                    .collect(),
            );
        }
        let scope = |w: &W| w[0] >= 13 || *w == [12, 2, 0, 0, 0] || *w == [12, 2, 2, 2, 2];
        let b = value(&coeff([13, 1, 1, 1, 1]), ids) - 2;
        if b > 0
            && value(&coeff([11, 1, 1, 1, 1]), ids) + b < 2 * value(&coeff([12, 0, 0, 0, 0]), ids)
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5 + b
            && a.rows.iter().all(|(w, r)| {
                w[0] < 13
                    || *w == [13, 1, 1, 1, 1]
                    || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t)
            })
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| {
                        coeff([11, 1, 1, 1, 1])[j] > 0
                            || coeff([12, 0, 0, 0, 0])[j] < 0
                            || a.rows.iter().any(|(w, r)| scope(w) && r[j] != 0)
                    })
                    .collect(),
            );
        }
        let scope = |w: &W| w[0] >= 13 || *w == [12, 2, 0, 0, 0] || *w == [12, 2, 2, 2, 2];
        let b = value(&coeff([13, 1, 1, 1, 1]), ids) - 2;
        if b > 0
            && value(&coeff([11, 3, 3, 1, 1]), ids) < 11 + 4 * b
            && value(&coeff([12, 2, 2, 2, 2]), ids) == 5 + b
            && a.rows.iter().all(|(w, r)| {
                w[0] < 13
                    || *w == [13, 1, 1, 1, 1]
                    || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t)
            })
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| {
                        coeff([11, 3, 3, 1, 1])[j] > 0
                            || a.rows.iter().any(|(w, r)| scope(w) && r[j] != 0)
                    })
                    .collect(),
            );
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
            && value(&coeff([12, 2, 2, 2, 2]), ids) > 5
        {
            for j in [[12, 2, 2, 0, 0], [12, 2, 2, 2, 0]] {
                let row = combine(&[([11, 3, 3, 1, 1], 1), (j, -1)]);
                if value(&row, ids) < 9 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| {
                                row[j] > 0
                                    || a.rows.iter().any(|(w, r)| {
                                        (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[j] != 0
                                    })
                            })
                            .collect(),
                    );
                }
            }
        }
        let extra = value(&coeff([14, 0, 0, 0, 0]), ids) - 1;
        if extra > 0
            && a.rows.iter().all(|(w, r)| {
                w[0] < 13
                    || if *w == [14, 0, 0, 0, 0] {
                        true
                    } else if *w == [13, 1, 1, 1, 1] {
                        value(r, ids) == 2 + 2 * extra
                    } else {
                        wall.iter().any(|(q, t)| q == r && value(r, ids) == *t)
                    }
            })
        {
            let row = combine(&[([11, 1, 1, 1, 1], 1), ([12, 0, 0, 0, 0], -2)]);
            if value(&row, ids) < 0 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&j| {
                            row[j] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[j] != 0)
                        })
                        .collect(),
                );
            }
        }
        if a.rows
            .iter()
            .all(|(w, r)| w[0] < 13 || wall.iter().any(|(q, t)| q == r && value(r, ids) == *t))
        {
            let hz = combine(&[([11, 3, 1, 1, 1], 1), ([12, 2, 2, 0, 0], -1)]);
            if value(&coeff([12, 2, 2, 2, 2]), ids) > 5 && value(&hz, ids) < 7 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&l| {
                            hz[l] > 0
                                || a.rows.iter().any(|(w, r)| {
                                    (w[0] >= 13 || *w == [12, 2, 2, 2, 2]) && r[l] != 0
                                })
                        })
                        .collect(),
                );
            }
            for (j, other, axis, bound) in [
                ([12, 2, 2, 0, 0], [12, 2, 2, 2, 0], [11, 3, 3, 1, 1], 9),
                ([12, 2, 2, 2, 0], [12, 2, 2, 0, 0], [11, 3, 3, 1, 1], 9),
                ([12, 2, 0, 0, 0], [12, 2, 2, 0, 0], [11, 3, 1, 1, 1], 7),
            ] {
                if value(&coeff(other), ids) > if other[2] == 0 { 0 } else { 3 } {
                    let mut row = combine(&[(axis, 1), (j, -1)]);
                    if axis[2] == 1 {
                        row = combine(&[(axis, 1), (j, -1), ([12, 2, 2, 2, 0], -1)]);
                    }
                    if value(&row, ids) < bound {
                        repairs.push(
                            opts.iter()
                                .copied()
                                .filter(|&l| {
                                    row[l] > 0
                                        || a.rows
                                            .iter()
                                            .any(|(w, r)| (w[0] >= 13 || *w == other) && r[l] != 0)
                                })
                                .collect(),
                        );
                    }
                }
            }
        }
        let extra = value(&coeff([14, 0, 0, 0, 0]), ids) - 1;
        if extra > 0
            && a.rows.iter().all(|(w, r)| {
                w[0] < 13
                    || if *w == [14, 0, 0, 0, 0] {
                        true
                    } else if *w == [13, 1, 1, 1, 1] {
                        value(r, ids) == 2 + 2 * extra
                    } else {
                        wall.iter().any(|(q, t)| q == r && value(r, ids) == *t)
                    }
            })
        {
            let row = combine(&[([11, 3, 3, 1, 1], 1), ([14, 0, 0, 0, 0], -5)]);
            if value(&row, ids) < 6 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&j| {
                            row[j] > 0 || a.rows.iter().any(|(w, r)| w[0] >= 13 && r[j] != 0)
                        })
                        .collect(),
                );
            }
        }
        if base.iter().all(|(r, t)| value(r, ids) == *t) {
            for i in 0..2 {
                let row = combine(&[
                    ([12, 2, 2, 0, 0], i),
                    ([12, 2, 2, 2, 0], 1),
                    ([13, 1, 1, 1, 1], -1 - 2 * i),
                ]);
                if value(&row, ids) < 1 - i as i128 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| row[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                            .collect(),
                    );
                }
            }
        }
        if base
            .iter()
            .all(|(r, t)| r == &coeff([14, 0, 0, 0, 0]) || value(r, ids) == *t)
            && value(&coeff([14, 0, 0, 0, 0]), ids) >= 1
        {
            for w in [[12, 2, 2, 0, 0], [12, 2, 2, 2, 0]] {
                let row = combine(&[(w, 1), ([13, 1, 1, 1, 1], -1), ([14, 0, 0, 0, 0], -1)]);
                if value(&row, ids) < 0 {
                    repairs.push(
                        opts.iter()
                            .copied()
                            .filter(|&j| row[j] > 0 || base.iter().any(|(r, _)| r[j] != 0))
                            .collect(),
                    );
                }
            }
        }
        let vz11 = coeff([11, 3, 1, 1, 1]);
        if wall.iter().all(|(r, t)| value(r, ids) == *t) && value(&vz11, ids) < 10 {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| vz11[j] > 0 || wall.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        let wr = combine(&[([11, 1, 1, 1, 1], 1), ([12, 0, 0, 0, 0], -2)]);
        if wall.iter().all(|(r, t)| {
            value(r, ids) == *t || r == &coeff([12, 2, 2, 2, 0]) || r == &coeff([12, 2, 2, 2, 2])
        }) && value(&wr, ids) < 0
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| wr[j] > 0 || wall.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        let equality = [
            0, 0, 0, 4, 6, 12, 13, 14, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
        ];
        let eqwall =
            |w: &W| w[0] >= 13 || w[0] == 12 && w[1] == 2 && w[2] == 2 || *w == [11, 3, 3, 1, 1];
        if a.rows
            .iter()
            .filter(|(w, _)| eqwall(w))
            .all(|(w, r)| value(r, ids) == value(r, &equality))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| eqwall(w) && r[i] != 0))
                    .collect(),
            );
        }
        let fifth = [0, 1, 2, 11, 16, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104];
        let fifth_test = |w: &W| {
            w[0] >= 12
                || matches!(
                    *w,
                    [11, 1, 1, 1, 1] | [11, 3, 1, 1, 1] | [10, 0, 0, 0, 0] | [10, 2, 2, 0, 0]
                )
        };
        if a.rows
            .iter()
            .all(|(w, r)| !fifth_test(w) || value(r, ids) == value(r, &fifth))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| fifth_test(w) && r[i] != 0))
                    .collect(),
            );
        }
        let zbase = [
            0, 2, 11, 12, 13, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
        ];
        let zfilter = |w: &W| {
            w[0] >= 13
                || w[0] == 12 && w[1] == 2 && (*w != [12, 2, 2, 0, 0])
                || *w == [11, 3, 1, 1, 1]
        };
        if a.rows
            .iter()
            .filter(|(w, _)| zfilter(w))
            .all(|(w, r)| value(r, ids) == value(r, &zbase))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| zfilter(w) && r[i] != 0))
                    .collect(),
            );
        }
        let vw = coeff([11, 3, 3, 1, 1]);
        if wall.iter().all(|(r, t)| value(r, ids) == *t) && value(&vw, ids) < 12 {
            if cost == 62185 {
                println!("V2 excludes {cost} {k:?}");
            }
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&j| vw[j] > 0 || wall.iter().any(|(r, _)| r[j] != 0))
                    .collect(),
            );
        }
        if ids.iter().collect::<Set<_>>().len() < 8 {
            repairs.push(opts.into_iter().filter(|i| !ids.contains(i)).collect());
        }
        if repairs.is_empty() {
            assert_eq!(cost, 65536);
            println!("boundary {cost} {k:?}");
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

        for d in [1] {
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
            // S W5 >= 9+2(a-2(b+p-8)+2) = 45+2a-4b-4p.
            let mut sp = [0; N];
            for (w, k) in [
                ([11, 1, 1, 1, 1], 1),
                ([13, 1, 1, 1, 1], 5),
                ([13, 3, 1, 1, 1], 1),
                ([12, 0, 0, 0, 0], -2),
                ([14, 2, 0, 0, 0], -2),
                ([14, 2, 2, 0, 0], 4),
                ([14, 2, 2, 2, 0], 4),
            ] {
                for i in 0..N {
                    sp[i] += k * a.rows[&w][i];
                }
            }
            sp[77] -= 37; // 45 +2 -8 -2
            let waive = 1 + (0..N).map(|i| (-sp[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in 47..77 {
                sp[i] += waive;
            }
            r.push(sp);
            let mut hh = a.rows[&[12, 4, 2, 2, 2]];
            for j in 0..N {
                hh[j] += a.rows[&[14, 2, 2, 2, 2]][j];
            }
            hh[77] -= 9;
            let price = 1 + (0..N).map(|j| (-hh[j]).max(0) * a.cap[j]).sum::<i64>();
            for j in 47..77 {
                hh[j] += price;
            }
            r.push(hh);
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
            let mut j = a.rows[&[11, 5, 3, 3, 3]];
            for (w, row) in &a.rows {
                if w[0] == 13 && w[1] >= 5 {
                    assert!(
                        row[..32].iter().all(|x| *x == 0)
                            && row[42..47].iter().all(|x| *x == 0)
                            && row[77] == 0
                            && row[104] == 0,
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
            let mut trace = a.rows[&[14, 0, 0, 0, 0]];
            trace[104] -= 1;
            r.push(trace);
            let mut high = a.rows[&[11, 3, 3, 3, 3]];
            let mut mid = a.rows[&[11, 3, 3, 1, 1]];
            for i in 0..N {
                high[i] += a.rows[&[13, 3, 3, 3, 3]][i] + a.rows[&[13, 3, 3, 3, 1]][i];
                mid[i] += a.rows[&[13, 3, 3, 1, 1]][i]
                    + a.rows[&[13, 3, 3, 3, 1]][i]
                    + a.rows[&[13, 3, 1, 1, 1]][i];
            }
            high[104] -= 10;
            mid[104] -= 23;
            for row in [&mut high, &mut mid] {
                let p = 1 + (0..N).map(|i| (-row[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in (32..42).chain(47..77) {
                    row[i] += p;
                }
            }
            r.extend([high, mid]);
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
            assert_eq!(cutoff, 65537);
            println!("ties {}", answers.len());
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
