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
            .filter(|&i| {
                if ids.iter().any(|&k| k >= 42) {
                    i < 27 || i == 27 || i == 42 || i == 43
                } else {
                    i < 17 || i == 27
                }
            })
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
        let swscope = |w: &W| {
            w[0] >= 13
                || *w == [12, 2, 2, 0, 0]
                || *w == [12, 2, 2, 2, 0]
                || *w == [12, 2, 2, 2, 2]
                || w[0] == 12 && w[1] >= 4
        };
        let swbase = [
            0, 0, 6, 12, 12, 13, 13, 13, 14, 14, 14, 14, 15, 15, 17, 17, 17, 18, 18, 18, 19, 21,
            27, 27, 28, 28, 29,
        ];
        if a.rows
            .iter()
            .all(|(w, r)| !swscope(w) || value(r, ids) == value(r, &swbase))
        {
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| a.rows.iter().any(|(w, r)| swscope(w) && r[i] != 0))
                    .collect(),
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
        let mut r = constraints(&a);
        let mut edge = [0; N];
        for j in 12..27 {
            edge[j] = a.rows[&[12, 2, 2, 0, 0]][j] + a.rows[&[12, 2, 2, 2, 0]][j];
        }
        println!("edge {:?}", &edge[12..27]);
        r.push(edge);

        let mut seen = Set::new();
        let mut l = 65537;
        let mut ans = vec![];
        let mut cnt = M::new();
        let d: Row = std::array::from_fn(|j| dimension(a.keys[j]));

        for v in include_str!("ten_upper13.log")
            .lines()
            .map(nums)
            .filter(|v| v[14] < 65537 && v[1] > 0 && v[2] + v[3] == 0)
        {
            let z = v[0];
            assert!(v[1] <= 2);
            let b = &v[4..14];
            let mut ids = vec![28, 29];
            if v[1] == 2 {
                ids.extend([28, 29]);
            }
            for _ in 0..z {
                ids.extend([27, 28]);
            }
            for j in (17..27).rev() {
                ids.extend(vec![j; v[j - 2] as usize])
            }
            let mut g4 = 0;
            let mut g3 = 0;
            for j in 12..27 {
                let mut w = [12, 2, 2, 2, 2];
                let r = a.rows[&w][j];
                w[4] = 0;
                let s = a.rows[&w][j] + r;
                if j < 17 {
                    assert_eq!((r, s), (i64::from(j == 16), i64::from(j == 15)));
                }
                let n = ids.iter().filter(|&&i| i == j).count() as i64;
                g4 += n * r;
                g3 += n * s;
            }
            ids.extend(vec![16; (-g4).max(0) as usize]);
            ids.extend(vec![15; (-g3).max(0) as usize]);

            let mut r = r.clone();
            if z == 1 && v[1] == 1 && b[5] == 0 && b[6] == 0 && b[3] == 0 {
                let mut extra = [0; N];
                for w in [[12, 2, 2, 0, 0], [12, 2, 2, 2, 0], [12, 2, 2, 2, 2]] {
                    for i in 0..N {
                        extra[i] += a.rows[&w][i];
                    }
                }
                for i in 0..N {
                    extra[i] -= 3 * a.rows[&[13, 1, 1, 1, 1]][i];
                }
                extra[29] -= 7;
                r.push(extra);
                let mut e = [0; N];
                for j in 0..N {
                    e[j] = a.rows[&[12, 2, 2, 2, 0]][j] + 2 * a.rows[&[12, 2, 2, 2, 2]][j]
                        - 3 * a.rows[&[13, 1, 1, 1, 1]][j];
                }
                e[29] -= 7;
                r.push(e);
                let mut edge = [0; N];
                for j in 0..N {
                    edge[j] = a.rows[&[12, 2, 2, 0, 0]][j]
                        + 2 * a.rows[&[12, 2, 0, 0, 0]][j]
                        + a.rows[&[12, 2, 2, 2, 2]][j]
                        - a.rows[&[13, 1, 1, 1, 1]][j];
                }
                edge[29] -= 5;
                r.push(edge);
                let mut row = a.rows[&[12, 2, 2, 2, 0]];
                row[29] -= 2;
                r.push(row);
            }
            if z == 1 && v[1] == 1 {
                let mut spin = [0; N];
                for i in 0..N {
                    spin[i] = a.rows[&[12, 2, 2, 2, 0]][i] + 2 * a.rows[&[12, 2, 2, 2, 2]][i]
                        - 4 * a.rows[&[13, 1, 1, 1, 1]][i];
                }
                spin[29] -= 6;
                r.push(spin);
                let more = |q: &[usize], price: i64| {
                    let mut x = [0; N];
                    for i in 0..N {
                        for &h in q {
                            let mut w = [12, 0, 0, 0, 0];
                            w[1..=h].fill(2);
                            x[i] += a.rows[&w][i];
                        }
                        x[i] += price * a.rows[&[13, 1, 1, 1, 1]][i];
                    }
                    x[29] -= price;
                    x
                };
                if b[0] == 0 && b[3] == 0 {
                    let mut q = more(&[4], 3);
                    for i in 0..N {
                        q[i] -= 3 * a.rows[&[13, 1, 1, 1, 1]][i];
                    }
                    r.push(q);
                }
                let mut dual = more(&[0, 4], 2);
                for i in 0..N {
                    dual[i] -= 5 * a.rows[&[13, 1, 1, 1, 1]][i];
                }
                r.push(dual);
                if b[3] == 0 && b[5] == 0 && b[6] == 0 {
                    let mut q = more(&[3], 2);
                    for i in 0..N {
                        q[i] -= 3 * a.rows[&[13, 1, 1, 1, 1]][i];
                    }
                    r.push(q);
                }
                let mut g12 = more(&[1, 2], 2);
                for i in 0..N {
                    g12[i] -= 4 * a.rows[&[13, 1, 1, 1, 1]][i];
                }
                r.push(g12);
                let mut joint = more(&[1, 2, 3], 5);
                for i in 0..N {
                    joint[i] -= 7 * a.rows[&[13, 1, 1, 1, 1]][i];
                }
                r.push(joint);
                r.push(more(&[1, 2], 2));
                r.push(more(&[1, 2, 3], 5));
                r.push(more(
                    &[3],
                    if b[0] == 0 && b[2] == 0 && b[3] == 0 {
                        3
                    } else {
                        2
                    },
                ));
                if b[0] >= 1 && b[1..7] == [1, 1, 0, 1, 0, 0] {
                    r.push(more(&[2, 4], 5));
                    r.push(more(&[2, 3, 4], 8));
                    for (g, price, penalty) in [
                        (vec![2, 3, 3, 4, 4, 4], 15, 6),
                        (vec![2, 3, 3, 4], 10, 4),
                        (vec![3, 4], 4, 3),
                    ] {
                        let mut q = more(&g, price);
                        for i in 0..N {
                            q[i] -= (price + penalty) * a.rows[&[13, 1, 1, 1, 1]][i];
                        }
                        r.push(q);
                    }
                    r.push(more(&[2, 3, 4, 4, 4], 13));
                    r.push(more(&[1], 1));
                    r.push(more(&[1, 3, 4, 4], 9));
                    r.push(more(&[3, 4, 4], 8));
                    r.push(more(&[3, 4], 6));
                    r.push(more(&[1, 3, 3, 4], 9));
                    r.push(more(&[1, 2, 2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4], 31));
                    // G3 at 2 forces every S line through G1.
                    let mut third = g12;
                    let slack = 2
                        + (0..N)
                            .map(|i| a.cap[i] * a.rows[&[13, 1, 1, 1, 1]][i].max(0))
                            .sum::<i64>();
                    for i in 0..N {
                        third[i] +=
                            slack * a.rows[&[12, 2, 2, 2, 0]][i] - a.rows[&[13, 1, 1, 1, 1]][i];
                    }
                    third[29] -= 2 + 2 * slack;
                    r.push(third);
                    let mut high = g12;
                    for i in 0..N {
                        high[i] += 2 * a.rows[&[12, 2, 2, 2, 0]][i];
                    }
                    high[29] -= 6;
                    r.push(high);
                    let mut new = g12;
                    for i in 0..N {
                        new[i] +=
                            2 * a.rows[&[12, 2, 2, 2, 2]][i] - 2 * a.rows[&[13, 1, 1, 1, 1]][i];
                    }
                    new[29] -= 6;
                    r.push(new);
                }
                if b[1..7] == [1, 0, 0, 0, 1, 0] || b[1..7] == [0, 1, 1, 0, 0, 0] {
                    r.push(more(&[3, 4], 5));
                }
                if b[1..7] == [0, 1, 1, 0, 0, 0] {
                    r.push(more(&[2, 3, 4], 8));
                    if b[0] == 0 {
                        r.push(more(&[1, 2, 3, 4], 8));
                    }
                }
            }
            if z > 0 && b[0] == 0 && b[3] == 0 && b[5] == 0 && b[6] == 0 {
                *cnt.entry("no singlet").or_insert(0) += 1;
                continue;
            }
            if b[0] < 0 {
                *cnt.entry("D4000").or_insert(0) += 1;
                continue;
            }
            if v[1] == 1 && z == 0 && b[2] < 0 {
                *cnt.entry("O4220").or_insert(0) += 1;
                continue;
            }
            if v[1] == 1 && z == 0 && b[3] == 0 && b[6] == 0 {
                *cnt.entry("joint2220").or_insert(0) += 1;
                continue;
            }
            if v[1] == 1
                && z == 1
                && b[6] == 0
                && (b[5] == 0 || b[3] == 0)
                && b[1] + b[2] + b[3] < 2
            {
                *cnt.entry("two sevens").or_insert(0) += 1;
                continue;
            }
            if b[5] == 0 && b[6] == 0 && b[2] <= 0 {
                *cnt.entry("G2").or_insert(0) += 1;
                continue;
            }
            let room = 65537 - ids.iter().map(|&i| d[i]).sum::<i64>();
            let tag = if room <= 0 {
                "price"
            } else if z == 0 && b[1..7] == [0; 6] {
                "tight"
            } else if v[1] > 1
                && z == 0
                && b[5] == 0
                && b[6] == 0
                && 7 * b[1] + 21 * b[2] + 35 * b[3] + 27 * b[4] < 48 * v[1]
            {
                "wideW"
            } else if v[1] > 1 {
                assert_eq!(v[1], 2);
                let p = 65537 - room;
                let old = l;
                best(&a, &r, &mut ids, p, &mut l, &mut seen, &mut ans);
                if old != l {
                    println!("new {l} {:?} upper {v:?}", ans.last());
                }
                "twoW"
            } else if z >= 1
                && b[5] == 0
                && b[6] == 0
                && b[0].min(z) + 7 * b[1] + 21 * b[2] + 35 * b[3] + 27 * b[4] < 48 + 8 * z
            {
                "split56"
            } else if z == 1 && b[1..7] == [0, 0, 0, 0, 1, 0] {
                "Z-miss"
            } else if b[0] < 0 && b[1] == 0 {
                "noH1"
            } else if b[1] < 0 {
                "H2"
            } else if b[5] == 0
                && b[6] == 0
                && ((z == 0 && (b[4] == 0 || b[3] == 0))
                    || (b[4] == 0 && b[2] < 0)
                    || (b[3] == 0 && (b[4] == 0 || b[2] == 0)))
            {
                "prior"
            } else if z == 1 && b[5] == 0 && b[2] < 0 {
                "deficit"
            } else if z == 1 && b[1..7] == [0, 0, 1, 0, 0, 0] {
                "mixed35"
            } else if z == 0 && b[1..7] == [0, 0, 0, 0, 1, 0] {
                "hook105"
            } else if z == 0 && b[5] == 0 && b[6] == 0 {
                "hook35"
            } else {
                let p = 65537 - room;
                let old = l;
                best(&a, &r, &mut ids, p, &mut l, &mut seen, &mut ans);
                if old != l {
                    println!("new {l} {:?} upper {v:?}", ans.last());
                }
                "integer"
            };
            *cnt.entry(tag).or_insert(0) += 1;
        }

        println!("m13 {cnt:?} nodes {} best {l} {:?}", seen.len(), ans.last());
    }
}
fn main() {
    check::run()
}
